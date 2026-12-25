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


(* Tests the flags of the model file that switch on higher-order
   corrections and imply other flags. *)

Get["utils/load-FlexibleSUSY.m"];
Needs["TestSuite`", "TestSuite.m"];

Print["testing the SM RGE flags set by FSCheckFlags[] ..."];

TestFlags[setFlag_, expected_] :=
    Block[{FSCalculateDecays = False,
           UseHiggs2LoopSM   = False, UseHiggs3LoopSM   = False,
           UseHiggs4LoopSM   = False, UseYukawa3LoopQCD = False,
           UseYukawa4LoopQCD = False, UseSMAlphaS3Loop  = False,
           UseSMAlphaS4Loop  = False, UseSM3LoopRGEs    = False,
           UseSM4LoopRGEs    = False, UseSM5LoopRGEs    = False},
          ReleaseHold[setFlag];
          FlexibleSUSY`Private`FSCheckFlags[];
          TestEquality[{UseSM3LoopRGEs, UseSM4LoopRGEs, UseSM5LoopRGEs}, expected];
         ];

TestFlags[Hold[Null]                    , {False, False, False}];
TestFlags[Hold[UseSM3LoopRGEs    = True], {True , False, False}];
TestFlags[Hold[UseSM4LoopRGEs    = True], {True , True , False}];
TestFlags[Hold[UseSM5LoopRGEs    = True], {True , True , True }];
TestFlags[Hold[UseHiggs3LoopSM   = True], {True , False, False}];
TestFlags[Hold[UseHiggs4LoopSM   = True], {True , True , True }];
TestFlags[Hold[UseYukawa4LoopQCD = True], {True , True , False}];

Print["testing that the flags are set before the beta functions are read ..."];

(* the calls in the definition of MakeFlexibleSUSY[], in their order *)
calls = Cases[DownValues[MakeFlexibleSUSY],
              f:(FlexibleSUSY`Private`FSCheckFlags |
                 ReadSARAHBetaFunctions) :> SymbolName[f],
              Infinity, Heads -> True];

TestEquality[calls, {"FSCheckFlags", "ReadSARAHBetaFunctions"}];

Print["testing the warning for fields beyond the SM ..."];

CountWarnings[flag_, fieldsBeyondSM_] :=
    Block[{warnings = 0, UseSM3LoopRGEs = flag, Utils`FSFancyWarning},
          Utils`FSFancyWarning[__] := warnings++;
          FlexibleSUSY`Private`CheckSMRGEFlags[fieldsBeyondSM];
          warnings
         ];

TestEquality[CountWarnings[False, {Glu}], 0];
TestEquality[CountWarnings[True , {}   ], 0];
TestEquality[CountWarnings[True , {Glu}], 1];

PrintTestSummary[];
