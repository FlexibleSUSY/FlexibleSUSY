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

BeginPackage["Traces`", {"SARAH`", "BetaFunction`", "CConversion`", "Parameters`"}];

CreateTraceRules::usage="takes a list of traces and returns a list of
rules to replace the traces by their C/C++ variables.";

ConvertSARAHTraces::usage="takes SARAH's `TraceAbbr' and returns a
two-component list, where the first entry is string of C/C++ variable
definitions that hold the trace values.  The second entry is a list of
rules to replace the traces by their C/C++ variables.";

CreateTraceDefs::usage="";
CreateTraceCalculation::usage="";
CreateSARAHTraceDefs::usage="";
CreateSARAHTraceCalculation::usage="";
CreateLocalCopiesOfTraces::usage="";
CreateLocalCopiesOfSARAHTraces::usage="";
FindSARAHTraces::usage="";

SARAHTrace;

Begin["`Private`"];

GetSARAHTraceName[Traces`SARAHTrace[name_, expr_]] := name;
GetSARAHTraceExpr[Traces`SARAHTrace[name_, expr_]] := expr;

ConvertToScalar[expr_] :=
    expr /. {
        SARAH`MatMul[a_, b_] :> SARAH`ScalarProd[a, b],
        SARAH`MatMul[a_, b__] :> SARAH`ScalarProd[a, SARAH`MatMul[b]]
            };

FindSARAHTraces[expr_, sarahTraces_List] :=
    Module[{traceSymbols},
           traceSymbols = DeleteDuplicates[Flatten[GetSARAHTraceName /@ sarahTraces]];
           Select[traceSymbols, (!FreeQ[expr,#])&]
          ];

(* Soft scalar masses m^2_{ij} phi_i^* phi_j of a single field, which
   are hermitian.  SARAH`ListSoftBreakingScalarMasses also contains
   those that mix two different fields (SA`ListM2ijOFF), which aren't.
   SARAH defines the list only for supersymmetric models. *)
GetHermitianSoftScalarMasses[] :=
    If[TrueQ[SARAH`SupersymmetricModel] && ListQ[SARAH`ListSoftBreakingScalarMasses],
       Complement[DeleteDuplicates[SARAH`ListSoftBreakingScalarMasses],
                  Cases[SA`ListM2ijOFF, _Symbol, Infinity]],
       {}
      ];

(* SARAH (4.15.5) writes hermitian soft masses conjugated inside some
   traces of TraceAbbr, e.g. trace[Yd, Adj[Yd], conj[md2]] and
   trace[Yd, conj[mq2], Adj[Yd]] in the 2-loop trace Tr3[1] (S' of
   Martin and Vaughn), while its beta functions contain the same traces
   without the conjugation, e.g. trace[md2, Yd, Adj[Yd]].  For a
   hermitian matrix conj[m] is the transpose of m, so the conjugated
   trace breaks the covariance of the 2-loop beta functions under
   flavour rotations and rephasings of the fields whenever the soft
   masses are complex and the Yukawa couplings mix flavours.  Remove the
   conjugation.  HoldPattern is needed, because SARAH evaluates
   conj[m_Symbol] to m_Symbol. *)
(* rule conj[m] -> m for the hermitian soft masses m.  The condition
   must be inside the pattern (a Condition around the whole right-hand
   side would be a condition on this definition), and the rule must be
   built here as a whole, as Mathematica renames the pattern variable
   when it inserts masses. *)
RemoveConjugationRule[masses_List] :=
    HoldPattern[Susyno`LieGroups`conj[m_Symbol /; MemberQ[masses, m]]] :> m;

RemoveConjugationOfSoftMassesInTraces[expr_, masses_List] :=
    With[{rule = RemoveConjugationRule[masses]},
         expr /. SARAH`trace[args__] :> (SARAH`trace @@ ({args} /. rule))
        ];

(* The workaround is applied only to the SARAH versions known to have
   the bug.  A later SARAH could also fix it by transposing the rest of
   the trace (tr(Yd Yd^+ md2) = tr(conj[md2] conj[Yd] Tp[Yd])), where
   the conjugation is right; removing it would bring the bug back.  For
   a newer SARAH that still writes conjugated soft masses in traces,
   ConvertSARAHTraces warns instead: run test_CMSSMCKM_beta_covariance
   with and without the workaround and update lastSARAHWithTraceBug. *)
lastSARAHWithTraceBug = {4, 15, 5};

SARAHHasTraceConjugationBug[] := SARAHHasTraceConjugationBug[SA`Version];

SARAHHasTraceConjugationBug[version_String] :=
    With[{v = Take[PadRight[Utils`DecomposeVersionString[version], 3], 3]},
         TrueQ[Utils`VersionOrderGtEqThan[lastSARAHWithTraceBug, v]]
        ];

HasConjugatedSoftMassesInTraces[expr_, masses_List] :=
    !FreeQ[Cases[{expr}, _SARAH`trace, Infinity], First[RemoveConjugationRule[masses]]];

ConvertSARAHTraces[abbrs_] :=
    Module[{i, j, name, expr, traces = {}, masses = GetHermitianSoftScalarMasses[],
            removeConj = SARAHHasTraceConjugationBug[], conjugated = {}},
           For[i = 1, i <= Length[abbrs], i++,
               For[j = 1, j <= Length[abbrs[[i]]], j++,
                   {name, expr} = abbrs[[i,j]];
                   If[HasConjugatedSoftMassesInTraces[expr, masses],
                      If[removeConj,
                         expr = RemoveConjugationOfSoftMassesInTraces[expr, masses],
                         AppendTo[conjugated, name]
                        ];
                     ];
                   (* replace MatMul by ScalarProd *)
                   expr = ConvertToScalar[expr];
                   AppendTo[traces, Traces`SARAHTrace[name, expr]];
                  ];
              ];
           If[conjugated =!= {},
              Utils`FSFancyWarning[
                 "SARAH ", SA`Version, " writes conjugated soft masses in the traces ",
                 conjugated, ".  FlexibleSUSY removes this conjugation (a bug of SARAH <= ",
                 StringRiffle[ToString /@ lastSARAHWithTraceBug, "."], ") only for the SARAH versions",
                 " known to need it, so the traces are used as SARAH writes them.",
                 "  Check them with test_CMSSMCKM_beta_covariance (meta/Traces.m)."
              ];
             ];
           Return[traces];
          ];

GetTraceType[trace_] :=
    CConversion`ScalarType @
    If[Parameters`IsRealExpression[trace] || Parameters`AllModelParametersAreReal[],
       CConversion`realScalarCType,
       CConversion`complexScalarCType
      ];

GetTraceCType[trace_] :=
    CConversion`CreateCType[GetTraceType[trace]];

FindMultipleTraces[list_List] :=
    Module[{traces = Flatten[Cases[list, trace[__], Infinity]]},
           First /@ Select[Tally[traces], (#[[2]] > 1)&]
          ];

FindAllTraces[list_List] :=
    DeleteDuplicates[Flatten[Cases[list, trace[__], Infinity]]];

(* returns all traces appearing at a given loop level *)
FindAllTracesAt[list_List, loopOrder_Integer] :=
    DeleteDuplicates[Flatten[
        Cases[BetaFunction`GetBeta[#,loopOrder]& /@ list, trace[__], {0,Infinity}]
    ]];

(* returns traces appearing at a given loop level, but not below *)
FindAllTracesOnlyAt[list_List, loopOrder_Integer] :=
    Module[{tracesAtThisLevel, tracesBelow, loopsBelow = Table[i,{i,1,loopOrder-1}]},
           tracesBelow = DeleteDuplicates @ Flatten[FindAllTracesAt[list,#]& /@ loopsBelow];
           tracesAtThisLevel = FindAllTracesAt[list, loopOrder];
           Complement[tracesAtThisLevel, tracesBelow]
          ];

CreateTraceRules[traces_List] :=
    (Rule[#, CConversion`ToValidCSymbol[#]])& /@ FindAllTraces[traces];

CreateLocalCopiesOfSARAHTraces[expr_, sarahTraces_List, structName_String] :=
    Module[{traces = FindSARAHTraces[expr, sarahTraces], traceExprs, tracesAndExprs},
           tracesAndExprs = Select[sarahTraces, MemberQ[traces, GetSARAHTraceName[#]]&];
           StringJoin[("const " <> GetTraceCType[GetSARAHTraceExpr[#]] <>
                       " " <> CConversion`ToValidCSymbolString[GetSARAHTraceName[#]] <>
                       " = " <> structName <> "." <>
                       CConversion`ToValidCSymbolString[GetSARAHTraceName[#]] <>
                       ";\n")& /@ tracesAndExprs]
          ];

CreateLocalCopiesOfTraces[list_List, structName_String] :=
    StringJoin[("const " <> GetTraceCType[#] <>
               " " <> CConversion`ToValidCSymbolString[#] <>
               " = " <> structName <> "." <>
               CConversion`ToValidCSymbolString[#] <> ";\n")& /@ FindAllTraces[list]];

CreateTraceDefs[list_List] :=
    StringJoin[(GetTraceCType[#] <> " " <> CConversion`ToValidCSymbolString[#] <> "{};\n")& /@ FindAllTraces[list]];

CreateSARAHTraceDefs[list_List] :=
    StringJoin[(GetTraceCType[GetSARAHTraceExpr[#]] <> " " <>
                CConversion`ToValidCSymbolString[GetSARAHTraceName[#]] <> "{};\n")& /@ list];

CreateCastedTraceExprStr[expr_] :=
    CConversion`CastTo[RValueToCFormString[expr], GetTraceType[expr]];

CreateTraceCalculation[list_List, structName_String] :=
    Module[{traces, Def},
           traces = {FindAllTracesOnlyAt[list,1], FindAllTracesOnlyAt[list,2], FindAllTracesOnlyAt[list,3]};
           Def[expr_] := (structName <> "." <> CConversion`ToValidCSymbolString[expr] <>
                          " = " <> CreateCastedTraceExprStr[expr] <> ";\n");
           StringJoin /@ Map[Def, traces, {2}]
          ];

CreateSARAHTraceCalculation[list_List, structName_String] :=
    Parameters`CreateLocalConstRefsForInputParameters[list] <>
    "\n" <>
    StringJoin[(structName <> "." <>
               CConversion`ToValidCSymbolString[GetSARAHTraceName[#]] <>
               " = " <> CreateCastedTraceExprStr[GetSARAHTraceExpr[#]] <>
               ";\n")& /@ list];

End[];

EndPackage[];
