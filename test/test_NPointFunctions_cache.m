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

(* The FeynArts model file and the cached n-point functions must not be used
   any more after a change of the SARAH model files. *)

Needs["SARAH`"];
Needs["TestSuite`", "TestSuite.m"];
Needs["FlexibleSUSY`", "FlexibleSUSY.m"];
Needs["NPointFunctions`", "NPointFunctions.m"];

Begin["NPointFunctions`Private`"];

dir = CreateDirectory[];
write[file_, text_] := (Export[file, text, "Text"]; file);

SARAH`ModelFile     = write[FileNameJoin[{dir, "Model.m"}], "field A"];
SARAH`ParameterFile = write[FileNameJoin[{dir, "parameters.m"}], "parameters"];
SARAH`ParticleFile  = write[FileNameJoin[{dir, "particles.m"}], "particles"];

modelFile = FileNameJoin[{dir, "ModelEWSB.mod"}];
meta = {{{Fe, Fe}, {Fe, Fe}}, {NPointFunctions`Observable -> None, NPointFunctions`LoopLevel -> 1}};

Print["Testing the stamp of the FeynArts model file ..."];

TestEquality[ModelFileIsUpToDate[modelFile], False];
write[modelFile, "model file"];
(* without a stamp, e.g. written by an older version *)
TestEquality[ModelFileIsUpToDate[modelFile], False];
WriteModelFileStamp[modelFile];
TestEquality[ModelFileIsUpToDate[modelFile], True];

Print["Testing changes of the SARAH model files ..."];

oldName = CacheNameForMeta[meta];
TestEquality[CacheNameForMeta[meta], oldName];

(
   original = Import[#, "Text"];
   write[#, original <> " changed"];
   TestEquality[ModelFileIsUpToDate[modelFile], False];
   TestNonEquality[CacheNameForMeta[meta], oldName];
   (* the same contents again, although the file is newer *)
   write[#, original];
   TestEquality[ModelFileIsUpToDate[modelFile], True];
   TestEquality[CacheNameForMeta[meta], oldName];
)& /@ {SARAH`ModelFile, SARAH`ParameterFile, SARAH`ParticleFile};

DeleteFile[modelFile];
TestEquality[ModelFileIsUpToDate[modelFile], False];

DeleteDirectory[dir, DeleteContents -> True];

End[];

PrintTestSummary[];
