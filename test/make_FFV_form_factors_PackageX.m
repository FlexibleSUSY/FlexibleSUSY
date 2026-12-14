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

(* Writes test/FFV_form_factors_PackageX.m, the reference of test/test_FFV_form_factors_analytic.m: the dipole and monopole
   coefficients of the six FFV diagram classes calculated with Package-X (tested with version 2.1.1). Not a test itself; run it from
   the FlexibleSUSY root directory with Package-X on $Path:

     math -noprompt -run 'AppendTo[$Path, "<dir with X>"]; Get["test/make_FFV_form_factors_PackageX.m"]; Quit[]'

   Kinematics: incoming fermion Fj (momentum p1, mass mj), outgoing fermion Fi (p2, mi), outgoing photon (q = p1 - p2,
   index mu). Couplings: incoming vertex (Fbar X Fj) iL PL + iR PR, outgoing vertex (Fibar X F) oL PL + oR PR, times
   gamma^al for a vector X. Only the numerators are written (no factors i, propagator signs or charges): loop momentum k,
   fermion momenta along the fermion flow, photon couplings (p + p')^mu (scalar), gamma^mu (fermion), g^{al mu} (vector -
   Goldstone), the standard triple gauge vertex, Feynman gauge. The loop denominators are in the order of the PVC
   arguments of test/FFV_form_factors_analytic.m, mB is the mass of the boson that emits the photon (mS or mV there) and
   mG that of the Goldstone boson of VSF and SVF. Written for each class: {A2L, A2R, A1L, A1R} with
   - A2L, A2R: the coefficient of ubar(p2) sigma^{mu nu} (p2 - p1)_nu P_{L,R} u(p1), with the PVC functions of Package-X
     and Dim the space-time dimension;
   - A1L, A1R: the slope d/dq^2 at q^2 = 0 of the coefficient of ubar(p2) gamma^mu P_{L,R} u(p1) for massless external
     fermions (mi = mj = 0), in closed form. *)

Needs["X`"];

Module[{g, sl, cin, cout, onshell, onshellMassless, line, extIn, extOut, amp, dip, slope, q2, res, stream, out, version},
   version = Quiet @ Check[Version /. List @@ Get[FileNameJoin[{ParentDirectory[DirectoryName[FindFile["X`"]]],
      "PacletInfo.m"}]], "(unknown version)"];
   g[a_] := LTensor[DiracG, a];
   sl[p_] := LDot[DiracG, p];
   cin = iL DiracPL + iR DiracPR;
   cout = oL DiracPL + oR DiracPR;
   (* q^2 = 0 with the external masses for the dipole; massless external fermions and q^2 for the monopole *)
   onshell = {LDot[p1, p1] -> mj^2, LDot[p2, p2] -> mi^2, LDot[p1, p2] -> (mi^2 + mj^2)/2};
   onshellMassless = {LDot[p1, p1] -> 0, LDot[p2, p2] -> 0, LDot[p1, p2] -> -q2/2};
   line[ms__] := FermionLine[{1, p2, extOut}, {1, p1, extIn}, DiracMatrix[ms]];
   amp["SSF"] := LoopIntegrate[Contract[line[cout, -sl[k] + mF Dirac1, cin] (LTensor[k + p1, mu] + LTensor[k + p2, mu])],
      k, {k, mF}, {k + p1, mB}, {k + p2, mB}];
   amp["FFS"] := LoopIntegrate[Contract[line[cout, sl[k + p2] + mF Dirac1, g[mu], sl[k + p1] + mF Dirac1, cin]],
      k, {k, mB}, {k + p1, mF}, {k + p2, mF}];
   amp["VVF"] := LoopIntegrate[Contract[line[g[be], cout, -sl[k] + mF Dirac1, g[al], cin] (
        LTensor[MetricG, al, be] (LTensor[p1 + k, mu] - LTensor[-(p2 + k), mu]) +
        LTensor[MetricG, be, mu] (LTensor[-(p2 + k), al] - LTensor[p2 - p1, al]) +
        LTensor[MetricG, mu, al] (LTensor[p2 - p1, be] - LTensor[p1 + k, be]))],
      k, {k, mF}, {k + p1, mB}, {k + p2, mB}];
   amp["FFV"] := LoopIntegrate[Contract[line[g[al], cout, sl[k + p2] + mF Dirac1, g[mu], sl[k + p1] + mF Dirac1, g[al], cin]],
      k, {k, mB}, {k + p1, mF}, {k + p2, mF}];
   amp["VSF"] := LoopIntegrate[Contract[line[cout, -sl[k] + mF Dirac1, g[mu], cin]],
      k, {k, mF}, {k + p1, mB}, {k + p2, mG}];
   amp["SVF"] := LoopIntegrate[Contract[line[g[mu], cout, -sl[k] + mF Dirac1, cin]],
      k, {k, mF}, {k + p1, mG}, {k + p2, mB}];
   dip[r_, P_] := Coefficient[Expand[r], line[LTensor[DiracS, mu, {-p1 + p2}], P]];
   slope[r_, P_] := Coefficient[Normal[LoopRefineSeries[Coefficient[Expand[r], line[g[mu], P]], {q2, 0, 1}]], q2];
   res = Table[
      c -> Module[{dipoles, monopoles},
         {extOut, extIn} = {mi, mj};
         dipoles = With[{r = amp[c] /. onshell}, {dip[r, DiracPL], dip[r, DiracPR]}];
         {extOut, extIn} = {0, 0};
         monopoles = With[{r = amp[c] /. onshellMassless}, Simplify[{slope[r, DiracPL], slope[r, DiracPR]}]];
         Join[dipoles, monopoles] /. {X`PVC -> Symbol["Global`PVC"], X`Dim -> Symbol["Global`Dim"]}],
      {c, {"SSF", "FFS", "VVF", "FFV", "VSF", "SVF"}}];
   If[!FreeQ[res, q2 | SeriesData],
      Print["Error: the series in q^2 failed: ", Short[res, 10]];
      Quit[1]];
   If[!FreeQ[res, s_Symbol /; Context[s] === "X`"],
      Print["Error: symbols of Package-X left: ", Union[Cases[res, s_Symbol /; Context[s] === "X`", Infinity]]];
      Quit[1]];
   out = FileNameJoin[{"test", "FFV_form_factors_PackageX.m"}];
   stream = OpenWrite[out, PageWidth -> Infinity];
   WriteString[stream, "(* Generated by test/make_FFV_form_factors_PackageX.m with Package-X ", version,
      ". Do not edit. *)\n\n"];
   Block[{$ContextPath = {"System`", "Global`"}}, Write[stream, Association[res]]];
   Close[stream];
   Print["Written ", out];
];
