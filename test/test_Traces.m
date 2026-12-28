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

Needs["TestSuite`", "TestSuite.m"];
Needs["Traces`", "Traces.m"];

conj = Susyno`LieGroups`conj;

Print["testing the SARAH versions with the conjugated soft masses in traces ..."];

TestEquality[Traces`Private`SARAHHasTraceConjugationBug /@ {"4.14.5", "4.15.5", "4.15.5.1"},
             {True, True, True}];
TestEquality[Traces`Private`SARAHHasTraceConjugationBug /@ {"4.15.6", "4.16", "5.0.0", "unknown"},
             {False, False, False, False}];

Print["testing RemoveConjugationOfSoftMassesInTraces[] ..."];

(* md2 is a hermitian soft mass, mHdHu2 mixes two fields *)
masses = {md2, mq2};

TestEquality[Traces`Private`RemoveConjugationOfSoftMassesInTraces[
                SARAH`trace[Yd, Adj[Yd], conj[md2]] + SARAH`trace[Yd, conj[mq2], Adj[Yd]], masses],
             SARAH`trace[Yd, Adj[Yd], md2] + SARAH`trace[Yd, mq2, Adj[Yd]]];

(* other conjugated matrices and conj outside of traces are kept *)
TestEquality[Traces`Private`RemoveConjugationOfSoftMassesInTraces[
                SARAH`trace[conj[Yd], Tp[Yd], conj[mHdHu2]] + conj[md2], masses],
             SARAH`trace[conj[Yd], Tp[Yd], conj[mHdHu2]] + conj[md2]];

TestEquality[Traces`Private`HasConjugatedSoftMassesInTraces[SARAH`trace[Yd, Adj[Yd], conj[md2]], masses], True];
TestEquality[Traces`Private`HasConjugatedSoftMassesInTraces[SARAH`trace[Yd, Adj[Yd], md2] + conj[md2], masses], False];

Print["testing ConvertSARAHTraces[] with and without the workaround ..."];

abbrs = {{{SARAH`Tr3[1], SARAH`trace[Yd, Adj[Yd], conj[md2]]}}};

Block[{SARAH`SupersymmetricModel = True,
        SARAH`ListSoftBreakingScalarMasses = {md2, mq2}, SA`ListM2ijOFF = {}},
   Block[{SA`Version = "4.15.5"},
      TestEquality[FreeQ[Traces`ConvertSARAHTraces[abbrs], HoldPattern[conj[md2]]], True]];
   (* a newer SARAH: the trace is used as it is, with a warning *)
   Block[{SA`Version = "4.16.0"},
      TestEquality[FreeQ[Traces`ConvertSARAHTraces[abbrs], HoldPattern[conj[md2]]], False]];
];

Print["testing GetHermitianSoftScalarMasses[] ..."];

Block[{SARAH`SupersymmetricModel = True,
       SARAH`ListSoftBreakingScalarMasses = {md2, mq2, md2, mHdHu2},
       SA`ListM2ijOFF = {{mHdHu2, Hd, Hu}}},
   TestEquality[Traces`Private`GetHermitianSoftScalarMasses[], {md2, mq2}]];

(* non-SUSY models: SARAH leaves ListSoftBreakingScalarMasses undefined *)
Block[{SARAH`SupersymmetricModel = False, SARAH`ListSoftBreakingScalarMasses, SA`ListM2ijOFF},
   TestEquality[Check[Traces`Private`GetHermitianSoftScalarMasses[], "message"], {}];
   TestEquality[Check[FreeQ[Traces`ConvertSARAHTraces[abbrs], HoldPattern[conj[md2]]], "message"], False]];

PrintTestSummary[];
