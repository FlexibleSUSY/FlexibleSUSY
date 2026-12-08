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

BeginPackage["NPointFunctions`", {"SARAH`"}];

CreateFAModelFile::usage = "";

Begin["`Private`"];

MakeModelFile[sarahInputDirs_, sarahOutputDir_, sarahStartArguments:{__String}, eigenstates_] := (
   SARAH`SARAH@SARAH`InputDirectories = sarahInputDirs;
   SARAH`SARAH@SARAH`OutputDirectory = sarahOutputDir;
   (* the model was already initialized in the main kernel: don't print it again *)
   Block[{Print}, SARAH`Start @@ sarahStartArguments];
   (* SARAH's conj[x] is x when x or its head is in realVar.  A real field of
      another eigenstate set named like a FeynArts field head, such as the
      gauge-eigenstate singlet S of ScalarLeptoquarks, would therefore drop the
      conjugation of every FeynArts scalar S[n] in the model file. Fields of the
      eigenstates used here can't have such names (CheckFeynArtsNames). *)
   SARAH`realVar = DeleteCases[SARAH`realVar,
      s_Symbol /; MemberQ[{"S", "F", "V", "U", "T"}, SymbolName@s]];
   SA`CurrentStates = eigenstates;
   SARAH`InitVertexCalculation[eigenstates, False];
   SARAH`partDefinition = SARAH`ParticleDefinitions@eigenstates;
   SARAH`Particles@SARAH`Current = SARAH`Particles@eigenstates;
   SARAH`ReadVertexList[eigenstates, False, False, True];
   SARAH`MakeCouplingLists;
   SARAH`MakeFeynArts[SARAH`Eigenstates -> eigenstates];
);

End[];
EndPackage[];
