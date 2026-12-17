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
(* Tests the FLHA lepton codes of BrLTo3L and LToLConversion in the blocks
   FWCOEF and IMFWCOEF (WriteOut`WriteObservable), which get the 1-based
   generation indices of the model file: mu -> e must give 1113, not 1315
   (bug 296). *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["Observables`", "Observables.m"];
Needs["WriteOut`", "WriteOut.m"];

Start["MSSM"];

Utils`DynamicInclude@FileNameJoin[{Directory[], "meta", "Observables", #, "WriteOut.m"}]& /@
   {"BrLTo3L", "LToLConversion"};

(* the FLHA operator codes (first field) of all entries *)
codes[block_, obs_] := DeleteDuplicates[
   First[StringSplit[#, ","]]& /@ WriteOut`WriteObservable[block, obs]];

Print["testing LToLConversion ..."];

TestEquality[codes["FWCOEF", FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All, 1]],
   {"1113", "11130202"}];
TestEquality[codes["IMFWCOEF", FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Au, All, 1]],
   {"1113", "11130202"}];

Print["testing BrLTo3L ..."];

TestEquality[codes["FWCOEF", FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, All, 1]],
   {"1113", "11131111"}];
TestEquality[codes["FWCOEF", FlexibleSUSYObservable`BrLTo3L[Fe, 3 -> {1, 2, 2}, All, 1]],
   {"1115", "11151313"}];
TestEquality[codes["IMFWCOEF", FlexibleSUSYObservable`BrLTo3L[Fe, 3 -> {2, 1, 1}, All, 1]],
   {"1315", "13151111"}];

PrintTestSummary[];
