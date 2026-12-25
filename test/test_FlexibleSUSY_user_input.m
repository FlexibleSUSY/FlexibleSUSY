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

(* Tests how the variables of the model file and the input parameters are
   prepared for the C++ code: indices, LHInput[], SLHA blocks, LibraryLink. *)

Get["utils/load-FlexibleSUSY.m"];
Needs["TestSuite`", "TestSuite.m"];

Print["testing ReplaceIndicesInUserInput[] ..."];

MatchingScaleInput    = {{Yx[3,3], pInput[1,2]}, {vu, VEV}};
EWSBInitialGuess      = {{mx2[1], pInput[2,2]}};
EWSBSubstitutions     = {{mx2[2], pInput[3,3] MuInput}};
TreeLevelEWSBSolution = {{mx2[1], Yx[2,3] + FlexibleSUSY`tadpole[1]}};
SUSYScaleInput        = {{Yx[1,1], pInput[1,1]}};

FlexibleSUSY`Private`ReplaceIndicesInUserInput[
    {Yx[i_,j_] :> Yx[i-1,j-1], mx2[i_] :> mx2[i-1]}];
FlexibleSUSY`Private`ReplaceIndicesInUserInput[
    {pInput[i_,j_] :> pInput[i-1,j-1]}];

TestEquality[MatchingScaleInput   , {{Yx[2,2], pInput[0,1]}, {vu, VEV}}];
TestEquality[EWSBInitialGuess     , {{mx2[0], pInput[1,1]}}];
TestEquality[EWSBSubstitutions    , {{mx2[1], pInput[2,2] MuInput}}];
TestEquality[TreeLevelEWSBSolution, {{mx2[0], Yx[1,2] + FlexibleSUSY`tadpole[1]}}];
TestEquality[SUSYScaleInput       , {{Yx[0,0], pInput[0,0]}}];

Print["testing RenameSLHAInputParametersInUserInput[] ..."];

MatchingScaleInput      = {{Yx, LHInput[Yx]}, {vu, LHInput[Yx[3,3]]}};
InitialGuessAtSUSYScale = {{Yx, LHInput[Yx]}};

FlexibleSUSY`Private`RenameSLHAInputParametersInUserInput[{{Yx, YxInput}}];

TestEquality[MatchingScaleInput     , {{Yx, YxInput}, {vu, YxInput[3,3]}}];
TestEquality[InitialGuessAtSUSYScale, {{Yx, YxInput}}];

Print["testing LibraryLink arguments of a rank-3 input parameter ..."];

rank3 = FSMathLink`Private`SetInputParameterArgumentsAndType[
    {lam, CConversion`TensorType[CConversion`realScalarCType, 2, 3, 4]}];

TestEquality[Length[rank3], 24];
TestEquality[ToString[First[#]]& /@ rank3,
             Flatten[Table["OptionValue[lam][[" <> StringRiffle[{i, j, k}, ","] <> "]]",
                           {i,2}, {j,3}, {k,4}]]];

Print["testing rank-3 entries of ExtraSLHAOutputBlocks ..."];

block = WriteOut`WriteExtraSLHAOutputBlock[{{RVLAM, {{1, 2, 3, x}}}}];

TestEquality[StringContainsQ[block, "FORMAT_RANK_THREE_TENSOR(1, 2, 3, (x)"], True];

PrintTestSummary[];
