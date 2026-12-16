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
(* Tests Observables`CheckObservables, which checks the observables
   requested in ExtraSLHAOutputBlocks at the start of the code
   generation (issue #71), in the MSSM, and
   Observables`ResolveObservableAliases (MuToEConversion, issue #1076). *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["Observables`", "Observables.m"];

Start["MSSM"];

(* returns "ok" if the check passes, otherwise the name of the
   message with which it quits *)
check[blocks_] :=
   Module[{out, result},
      Block[{Quit = Throw["quit", "quit"]&, $Output = {OpenWrite[]}},
         result = Catch[Observables`CheckObservables[blocks]; "ok", "quit"];
         out = ReadString[$Output[[1, 1]]];
         Close[$Output[[1]]];
      ];
      If[result === "ok", "ok",
         First[StringCases[out, "CheckObservables: " ~~ tag:WordCharacter.. :> tag], out]]
   ];

block[obs_] := {{FlexibleSUSYLowEnergy, {{1, obs}}}};

Print["testing valid observables ..."];

TestEquality[check[{
   {FlexibleSUSYOutput, NoScale, {{0, Hold[HighScale]}, {1, Hold[SUSYScale]}}},
   {FlexibleSUSYLowEnergy,
      {{21, FlexibleSUSYObservable`AMM[Fe[2]]},
       {22, FlexibleSUSYObservable`AMMUncertainty[Fe[2]]},
       {23, FlexibleSUSYObservable`EDM[Fe[1]]},
       {24, FlexibleSUSYObservable`EDM[Fd[3]]},
       {25, FlexibleSUSYObservable`aMuonGM2Calc},
       {26, FlexibleSUSYObservable`aMuonGM2CalcUncertainty},
       {27, FlexibleSUSYObservable`bsgamma},
       {28, FlexibleSUSYObservable`AMM[Cha[1]]},
       {29, FlexibleSUSYObservable`AMM[Glu]}}},
   {FWCOEF, Hold[SUSYScale],
      {{1, FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]},
       {2, FlexibleSUSYObservable`BrLToLGamma[Fe[3] -> {Fe[1], VP}]},
       {3, FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, All, 1]},
       {4, FlexibleSUSYObservable`BrLTo3L[Fe, 3 -> {2, 1, 1}, NoScalars, 0]},
       {5, FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All, 1]},
       {6, FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Au, Penguins, 1]},
       {7, FlexibleSUSYObservable`MuToEConversion[Al, All, 1]},
       {8, FlexibleSUSYObservable`MuToEConversion[Fe, Ti, {Vectors, Boxes}, 0]}}},
   {ALPHA, NoScale, {{ArcSin[Pole[ZH[2,2]]]}}}
}], "ok"];

TestEquality[check[{}], "ok"];

(* held symbols with values must not be evaluated by the check *)
Global`heldScale := Global`LowEnergyConstant[Global`MZ];
TestEquality[
   Check[check[{{FlexibleSUSYOutput, NoScale, {{0, Hold[Global`heldScale]}}},
                {FlexibleSUSYLowEnergy, {{21, FlexibleSUSYObservable`AMM[Fe[2]]}}}}],
         "messages"],
   "ok"];

Print["testing unknown observables ..."];

(* removed observables, documented until version 2.8 *)
TestEquality[check[block[FlexibleSUSYObservable`aMuon]], "errUnknown"];
TestEquality[check[block[FlexibleSUSYObservable`CpHiggsPhotonPhoton]], "errUnknown"];
(* typo *)
TestEquality[check[block[FlexibleSUSYObservable`AMMM[Fe[2]]]], "errUnknown"];
(* observable without the FlexibleSUSYObservable` context *)
TestEquality[check[block[Global`AMM[Fe[2]]]], "errContext"];
TestEquality[check[block[Global`bsgamma]], "errContext"];

Print["testing observables of the wrong form ..."];

TestEquality[check[block[FlexibleSUSYObservable`AMM]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`AMM[Fe[2], Fe[1]]]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`bsgamma[]]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, All]]], "errForm"];
(* the last two leptons must be a pair *)
TestEquality[check[block[FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 2}, All, 1]]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All]]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Al, All]]], "errForm"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Fe, 2 -> 1, Al, All, 1]]], "errForm"];

Print["testing invalid fields and generations ..."];

TestEquality[check[block[FlexibleSUSYObservable`AMM[Fe[4]]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`AMM[Fe[0]]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`AMM[Fe]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`AMM[Glu[1]]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`AMMUncertainty[hh[1]]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`EDM[Fx[1]]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLToLGamma[Fe, 4 -> 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLToLGamma[Fe[2] -> {Chi[1], VP}]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLToLGamma[Fe[2] -> {Fe[1], VZ}]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 4, 4}, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLTo3L[Fd, 2 -> {1, 1, 1}, All, 2]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, Tadpoles, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Pb, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[hh, 2 -> 1, Al, All, 1]]], "errArguments"];
(* the conversion is only defined for mu -> e (issue #1076) *)
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[Fe, 3 -> 1, Al, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[Fe, 1 -> 2, Al, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`LToLConversion[Fe, 3 -> 2, Al, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Pb, All, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Al, All, 2]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Fe, Al, Tadpoles, 1]]], "errArguments"];
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Fx, Al, All, 1]]], "errArguments"];
(* a field without muon and electron *)
TestEquality[check[block[FlexibleSUSYObservable`MuToEConversion[Fd, Al, All, 1]]], "errArguments"];

Print["testing the replacement of MuToEConversion and LToLConversion ..."];

(* returns the replaced blocks and whether a deprecation warning was printed *)
resolve[blocks_] :=
   Module[{out, result},
      Block[{$Output = {OpenWrite[]}},
         result = Observables`ResolveObservableAliases[blocks];
         out = ReadString[$Output[[1, 1]]];
         Close[$Output[[1]]];
      ];
      {result, StringQ[out] && StringContainsQ[StringDelete[out, WhitespaceCharacter], "deprecated"]}
   ];

TestEquality[resolve[block[FlexibleSUSYObservable`MuToEConversion[Al, All, 1]]],
   {block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All, 1]], False}];
TestEquality[resolve[block[FlexibleSUSYObservable`MuToEConversion[Fe, Au, Penguins, 0]]],
   {block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Au, Penguins, 0]], False}];
TestEquality[resolve[block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Ti, NoScalars, 1]]],
   {block[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Ti, NoScalars, 1]], True}];
(* other observables and held symbols stay as they are *)
TestEquality[resolve[{{FlexibleSUSYOutput, NoScale, {{0, Hold[Global`heldScale]}}},
                      {FWCOEF, {{1, FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]}}}}],
   {{{FlexibleSUSYOutput, NoScale, {{0, Hold[Global`heldScale]}}},
     {FWCOEF, {{1, FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]}}}}, False}];

(* the LibraryLink returns the observable as written in the model file *)
TestEquality[Observables`ObservableAsWritten[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All, 1]],
   FlexibleSUSYObservable`MuToEConversion[Al, All, 1]];
TestEquality[Observables`ObservableAsWritten[FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Ti, NoScalars, 1]],
   FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Ti, NoScalars, 1]];
TestEquality[Observables`ObservableAsWritten[FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]],
   FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]];

PrintTestSummary[];
