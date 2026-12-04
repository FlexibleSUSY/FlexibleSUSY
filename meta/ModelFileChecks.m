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

(* Numerical checks of formulas written by hand in the model file
   against the model's tree-level mass matrices.  Each check evaluates
   both sides at random real parameter values and returns

     {True, maxResidual}           the formula agrees,
     {False, maxResidual}          the formula disagrees,
     {Indeterminate, reason}       the check could not be done.

   Complex parameters are checked at real values (conj[x] -> x), which
   is enough to catch wrong normalizations and signs. *)

BeginPackage["ModelFileChecks`", {"SARAH`", "Parameters`", "TreeMasses`", "Utils`"}];

CheckVEVsFromMZ::usage = "CheckVEVsFromMZ[settings, massMatrices] checks
the settings of VEVs from the Z mass (MZDRbar, MZMSbar) in a list of
boundary conditions: with the VEVs set as in the generated code (all
right-hand sides evaluated with the old values), MZ^2 must be an
eigenvalue of the tree-level mass matrix of the neutral vector bosons.
VEVs that are neither set nor used by these settings, and gauge couplings
other than the hypercharge and SU(2)_L ones, are set to zero, so that
mixing with additional neutral vector bosons or contributions of
additional VEVs (approximations made on purpose) don't count.  Returns
{Indeterminate, reason} if there is no such setting.";

CheckEffectiveMu::usage = "CheckEffectiveMu[effectiveMu, massMatrices,
vevDefinitions, matterSector] checks that effectiveMu equals the higgsino entry of the
chargino mass matrix, i.e. the entry in the row of the down-type and the
column of the up-type higgsino.  vevDefinitions and matterSector are
SARAH`DEFINITION[eigenstates][SARAH`VEVs] and [SARAH`MatterSector].";

CheckEffectiveMASqr::usage = "CheckEffectiveMASqr[effectiveMASqr,
massMatrices, ewsbEquations, vevDefinitions, matterSector] checks that
effectiveMASqr equals the tree-level mass of the MSSM-like CP-odd Higgs
boson: the doublet block of the CP-odd mass matrix in the Landau gauge,
with the soft Higgs masses that appear in exactly one EWSB equation fixed
by the doublet EWSB equations (no tadpoles), has a massless Goldstone
boson, so its trace is the mass squared of the CP-odd state.
matterSector is SARAH`DEFINITION[eigenstates][SARAH`MatterSector].";

RunModelFileChecks::usage = "RunModelFileChecks[massMatrices,
ewsbEquations] runs the checks for the boundary conditions, EffectiveMu
and EffectiveMASqr of the current model and prints a warning for each
formula that fails.  EffectiveMu and EffectiveMASqr are only checked if
they are used, i.e. if the MSSM or NMSSM higher-order corrections are
switched on.";

Begin["`Private`"];

$numberOfPoints = 20;
$tolerance = 1*^-8;

IsUserSymbol[x_Symbol] := !MemberQ[{"System`"}, Context[x]];
IsUserSymbol[_] := False;

MakeCheckable[expr_] :=
    expr //. {
        HoldPattern[Susyno`LieGroups`conj[x_]] :> x,
        HoldPattern[SARAH`Conj[x_]] :> x,
        Conjugate[x_] :> x,
        Re[x_] :> x,
        Im[_] :> 0,
        SARAH`sum[i_, a_, b_, e_] :> Sum[e, {i, a, b}],
        SARAH`Delta[i_, j_] :> KroneckerDelta[i, j],
        FlexibleSUSY`GUTNormalization[g_] :> Parameters`GetGUTNormalization[g]
    };

(* parameters of an expression: compound ones (B[mu], T[lambda], Yu[0,0])
   first, then plain symbols *)
FindVariables[expr_] :=
    Module[{compound, plain},
           compound = DeleteDuplicates @ Cases[expr,
                          e : (h_Symbol[__]) /; IsUserSymbol[h] &&
                                                h =!= FlexibleSUSY`Phase,
                          {0, Infinity}];
           plain = DeleteDuplicates @ Cases[expr /. Thread[compound -> 0] /. FlexibleSUSY`Phase[_] -> 0,
                                            _Symbol?IsUserSymbol, {0, Infinity}, Heads -> False];
           Join[compound, plain]
          ];

RandomValues[vars_List] :=
    Thread[vars -> RandomChoice[{-1, 1}, Length[vars]] RandomReal[{0.2, 2}, Length[vars]]];

RelativeDifference[a_?NumericQ, b_?NumericQ] :=
    If[a == 0 && b == 0, 0, Abs[a - b] / Max[Abs[a], Abs[b]]];
RelativeDifference[___] := Indeterminate;

IsRealNumber[x_] := NumericQ[x] && Abs[Im[x]] <= 1*^-10 Max[1, Abs[x]];

(* runs check[] at $numberOfPoints random points; check[] returns a
   residual or Indeterminate (e.g. for points without a real solution) *)
CheckAtRandomPoints[check_, reason_String] :=
    Module[{res = Cases[Table[check[], {$numberOfPoints}], _?NumericQ]},
           Which[res === {}, {Indeterminate, reason},
                 Max[res] > $tolerance, {False, Max[res]},
                 True, {True, Max[res]}
                ]
          ];

FindMassMatrix[massMatrices_List, particle_] :=
    Cases[massMatrices, m_ /; MemberQ[Flatten[{TreeMasses`GetMassEigenstate[m]}], particle]];

(* VEV symbol -> names of the gauge eigenstates, from
   {SHd0, {vd, 1/Sqrt[2]}, {sigmad, I/Sqrt[2]}, {phid, 1/Sqrt[2]}} *)
GetVEVDefinition[vev_, vevDefinitions_List] :=
    Cases[vevDefinitions, d:{_, {v_, _}, ___} /; v === vev :> d];

(* ===== VEVs from the Z mass ===== *)

(* also VEVs with generation indices, e.g. the sneutrino VEVs vL[i] *)
IsVEVParameter[p_Symbol[__]] := Parameters`IsVEV[p];
IsVEVParameter[p_] := Parameters`IsVEV[p];

IsMZSetting[{p_, rhs_}] :=
    IsVEVParameter[p] && !FreeQ[rhs, FlexibleSUSY`MZDRbar | FlexibleSUSY`MZMSbar];
IsMZSetting[_] := False;

CheckVEVsFromMZ[settings_List, massMatrices_List] :=
    Module[{vevSettings, mzMatrix, setVEVs, rhs, matrix, usedVEVs, zeroRules, vars, mz},
           vevSettings = Select[settings, IsMZSetting];
           If[vevSettings === {}, Return[{Indeterminate, "no VEV is set from the Z mass"}]];
           mzMatrix = FindMassMatrix[massMatrices, SARAH`VectorZ];
           If[Length[mzMatrix] =!= 1,
              Return[{Indeterminate, "no mass matrix of the Z boson found"}]];
           matrix = MakeCheckable[TreeMasses`GetMassMatrix[First[mzMatrix]]];
           matrix = If[MatrixQ[matrix], matrix, {{matrix}}];
           setVEVs = First /@ vevSettings;
           rhs = MakeCheckable[Last /@ vevSettings];
           usedVEVs = Select[FindVariables[rhs], IsVEVParameter];
           zeroRules = Join[
               Thread[Complement[Select[FindVariables[matrix], IsVEVParameter], setVEVs, usedVEVs] -> 0],
               Thread[Complement[Select[FindVariables[matrix], Parameters`IsGaugeCoupling],
                                 {SARAH`hyperchargeCoupling, SARAH`leftCoupling}] -> 0]
           ];
           matrix = matrix /. zeroRules;
           vars = FindVariables[{rhs, matrix}];
           CheckAtRandomPoints[
               Function[
                   Module[{rnd = RandomValues[vars], newVEVs, eigenvalues},
                          rnd = rnd /. (p:(FlexibleSUSY`MZDRbar | FlexibleSUSY`MZMSbar) -> x_) :> (p -> Abs[x]);
                          newVEVs = N[rhs /. rnd];
                          If[!VectorQ[newVEVs, IsRealNumber], Return[Indeterminate, Module]];
                          mz = Cases[rnd, ((FlexibleSUSY`MZDRbar | FlexibleSUSY`MZMSbar) -> x_) :> x];
                          If[Length[mz] =!= 1, Return[Indeterminate, Module]];
                          eigenvalues = Eigenvalues[N[matrix /. Thread[setVEVs -> Re[newVEVs]] /. rnd]];
                          If[!VectorQ[eigenvalues, NumericQ], Return[Indeterminate, Module]];
                          Min[RelativeDifference[#, First[mz]^2]& /@ eigenvalues]
                         ]
               ],
               "the VEVs or the mass matrix could not be evaluated at real parameter values"]
          ];

CheckVEVsFromMZ[args___] := Utils`AssertOrQuit[False, CheckVEVsFromMZ::errArgs, {args}];
CheckVEVsFromMZ::errArgs = "Wrong arguments: `1`";

(* ===== EffectiveMu ===== *)

(* name of the Higgs doublet of a VEV, e.g. "Hd" for {SHd0, {vd, ...}, ...} *)
GetDoubletName[vev_, vevDefinitions_List] :=
    Module[{def = GetVEVDefinition[vev, vevDefinitions], name},
           If[def === {}, Return[None]];
           name = SymbolName[def[[1, 1]]];
           If[!StringMatchQ[name, "S" ~~ __ ~~ "0"], Return[None]];
           StringTake[name, {2, -2}]
          ];

(* position of the higgsino of the doublet in a list of gauge eigenstates *)
FindHiggsino[fields_List, doublet_String] :=
    Flatten @ Position[ToString /@ (fields /. Susyno`LieGroups`conj -> Identity),
                       s_String /; StringStartsQ[s, "F" <> doublet], {1}, Heads -> False];

CheckEffectiveMu[effectiveMu_, massMatrices_List, vevDefinitions_List, matterSector_List] :=
    Module[{chaMatrix, basis, hd, hu, iHd, iHu, entry, mu, vars},
           hd = GetDoubletName[SARAH`VEVSM1, vevDefinitions];
           hu = GetDoubletName[SARAH`VEVSM2, vevDefinitions];
           If[hd === None || hu === None,
              Return[{Indeterminate, "the Higgs doublets could not be identified"}]];
           (* chargino mass matrix with basis {{fWm, FHdm}, {fWp, FHup}} and
              mixing matrices {UM, UP} *)
           basis = Cases[matterSector,
                         {{l1_List, l2_List}, {{_, u1_}, {_, u2_}}} /;
                             FindHiggsino[l1, hd] =!= {} && FindHiggsino[l2, hu] =!= {} :> {l1, l2, {u1, u2}}];
           If[Length[basis] =!= 1,
              Return[{Indeterminate, "no chargino mass matrix with higgsinos found"}]];
           chaMatrix = Cases[massMatrices, m_ /; TreeMasses`GetMixingMatrixSymbol[m] === basis[[1, 3]]];
           If[Length[chaMatrix] =!= 1 || Length[TreeMasses`GetMassMatrix[First[chaMatrix]]] =!= Length[basis[[1, 1]]],
              Return[{Indeterminate, "no chargino mass matrix found"}]];
           iHd = FindHiggsino[basis[[1, 1]], hd];
           iHu = FindHiggsino[basis[[1, 2]], hu];
           If[Length[iHd] =!= 1 || Length[iHu] =!= 1,
              Return[{Indeterminate, "the higgsinos in the chargino mass matrix could not be identified"}]];
           entry = MakeCheckable[TreeMasses`GetMassMatrix[First[chaMatrix]][[First[iHd], First[iHu]]]];
           mu = MakeCheckable[effectiveMu];
           vars = FindVariables[{entry, mu}];
           CheckAtRandomPoints[
               Function[Module[{rnd = RandomValues[vars]}, RelativeDifference[N[mu /. rnd], N[entry /. rnd]]]],
               "EffectiveMu or the chargino mass matrix could not be evaluated"]
          ];

CheckEffectiveMu[args___] := Utils`AssertOrQuit[False, CheckEffectiveMu::errArgs, {args}];
CheckEffectiveMu::errArgs = "Wrong arguments: `1`";

(* ===== EffectiveMASqr ===== *)

IsGaugeFixingFunction[x_] := !FreeQ[x, s_Symbol /; StringStartsQ[SymbolName[s], "ThetaW"]];

(* Landau gauge: drop the gauge-fixing contributions, written with
   Cos[ThetaW[]], Sin[ThetaW[]] (and ThetaWp for a Z') *)
RemoveGaugeFixing[m_] := m /. (Cos | Sin)[x_ /; IsGaugeFixingFunction[x]] :> 0;

CheckEffectiveMASqr[effectiveMASqr_, massMatrices_List, ewsbEquations_List,
                    vevDefinitions_List, matterSector_List] :=
    Module[{ahMatrix, basis, sigma, idx, block, eqs, softMasses, eqsDoublet, mA2, vars},
           ahMatrix = FindMassMatrix[massMatrices, SARAH`PseudoScalar];
           If[Length[ahMatrix] =!= 1,
              Return[{Indeterminate, "no CP-odd mass matrix found"}]];
           basis = Cases[matterSector, {l_List, {ah_, _}} /; ah === SARAH`PseudoScalar :> l];
           sigma = (Cases[GetVEVDefinition[#, vevDefinitions], {_, _, {s_, _}, ___} :> s])& /@
                   {SARAH`VEVSM1, SARAH`VEVSM2};
           If[Length[basis] =!= 1 || !MatchQ[sigma, {{_}, {_}}],
              Return[{Indeterminate, "the CP-odd components of the Higgs doublets could not be identified"}]];
           idx = Flatten[Position[First[basis], First[#]]& /@ sigma];
           If[Length[idx] =!= 2,
              Return[{Indeterminate, "the CP-odd components of the Higgs doublets could not be identified"}]];
           block = MakeCheckable @ RemoveGaugeFixing[TreeMasses`GetMassMatrix[First[ahMatrix]][[idx, idx]]];
           eqs = MakeCheckable[ewsbEquations /. FlexibleSUSY`tadpole[_] -> 0];
           (* soft Higgs masses that appear in exactly one EWSB eq. and in the doublet block *)
           softMasses = Select[FindVariables[block],
                               (Count[eqs, e_ /; !FreeQ[e, #]] === 1 && Exponent[Total[eqs], #] === 1 &&
                                !IsVEVParameter[#])&];
           eqsDoublet = Select[eqs, !FreeQ[#, Alternatives @@ softMasses]&];
           If[Length[softMasses] =!= 2 || Length[eqsDoublet] =!= 2,
              Return[{Indeterminate, "the soft Higgs masses fixed by the EWSB eqs. could not be identified"}]];
           mA2 = MakeCheckable[effectiveMASqr];
           vars = Complement[FindVariables[{block, eqsDoublet, mA2}], softMasses];
           CheckAtRandomPoints[
               Function[
                   Module[{rnd = RandomValues[vars], sol, b},
                          sol = Quiet @ Solve[N[eqsDoublet /. rnd] == 0, softMasses];
                          If[Length[sol] =!= 1, Return[Indeterminate, Module]];
                          b = N[block /. First[sol] /. rnd];
                          If[!MatrixQ[b, NumericQ], Return[Indeterminate, Module]];
                          (* the Goldstone boson must be massless, otherwise the
                             gauge-fixing terms weren't identified *)
                          If[Min[Abs[Eigenvalues[b]]] > 1*^-10 Max[Abs[Eigenvalues[b]]], Return[Indeterminate, Module]];
                          RelativeDifference[N[mA2 /. rnd], Tr[b]]
                         ]
               ],
               "EffectiveMASqr or the CP-odd mass matrix could not be evaluated (or has no massless Goldstone boson)"]
          ];

CheckEffectiveMASqr[args___] := Utils`AssertOrQuit[False, CheckEffectiveMASqr::errArgs, {args}];
CheckEffectiveMASqr::errArgs = "Wrong arguments: `1`";

(* ===== driver ===== *)

FormatResidual[x_?NumericQ] :=
    ToString[NumberForm[N[x], 2, NumberFormat -> (If[#3 === "", StringTrim[#1, "."],
                                                    StringTrim[#1, "."] <> "e" <> #3]&)]];

ReportCheck[what_String, {True, res_}, _String] :=
    Print["   Check of ", what, ": OK (max. relative deviation ", FormatResidual[res], ")"];

ReportCheck[what_String, {False, res_}, hint_String] :=
    Utils`FSFancyWarning["The check of ", what, " against the model's tree-level mass matrices failed:",
                         " at random parameter values the relative deviation is up to ", FormatResidual[res], ". ", hint];

ReportCheck[what_String, {Indeterminate, reason_String}, _String] :=
    Print["   Note: ", what, " could not be checked: ", reason, "."];

UsesEffectiveMu[] :=
    SARAH`UseHiggs2LoopMSSM === True ||
    FlexibleSUSY`UseHiggs2LoopNMSSM === True ||
    FlexibleSUSY`UseMSSMYukawa2Loop === True ||
    FlexibleSUSY`UseMSSMAlphaS2Loop === True ||
    FlexibleSUSY`UseHiggs3LoopMSSM === True ||
    FlexibleSUSY`UseHiggs3LoopNMSSM === True;

UsesEffectiveMASqr[] :=
    FlexibleSUSY`UseHiggs2LoopNMSSM === True ||
    FlexibleSUSY`UseHiggs3LoopNMSSM === True;

RunModelFileChecks[massMatrices_List, ewsbEquations_List] :=
    Module[{vevDefs = SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`VEVs],
            matter = SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`MatterSector]},
           Print["Checking formulas of the model file numerically ..."];
           Do[If[Select[bc[[2]], IsMZSetting] =!= {},
                 ReportCheck["the VEVs set from the Z mass in " <> bc[[1]],
                             CheckVEVsFromMZ[bc[[2]], massMatrices],
                             "Check the normalization of the VEVs and of the gauge couplings (GUT-normalized g1 in FlexibleSUSY)."]],
              {bc, {{"LowScaleInput", FlexibleSUSY`LowScaleInput},
                    {"SUSYScaleInput", FlexibleSUSY`SUSYScaleInput},
                    {"HighScaleInput", FlexibleSUSY`HighScaleInput}}}];
           If[UsesEffectiveMu[],
              ReportCheck["EffectiveMu", CheckEffectiveMu[Parameters`GetEffectiveMu[], massMatrices, vevDefs, matter],
                          "EffectiveMu must be the higgsino mass parameter of the chargino mass matrix, with its sign."]];
           If[UsesEffectiveMASqr[],
              ReportCheck["EffectiveMASqr",
                          CheckEffectiveMASqr[Parameters`GetEffectiveMASqr[], massMatrices, ewsbEquations, vevDefs, matter],
                          "EffectiveMASqr must be the tree-level mass squared of the MSSM-like CP-odd Higgs boson."]];
          ];

RunModelFileChecks[args___] := Utils`AssertOrQuit[False, RunModelFileChecks::errArgs, {args}];
RunModelFileChecks::errArgs = "Wrong arguments: `1`";

End[];

EndPackage[];
