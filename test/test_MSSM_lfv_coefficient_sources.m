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
(* Tests which coefficients of the other LFV observables BrLTo3L,
   BrLToLGamma and LToLConversion run with their own (#984): only those of
   the same loop order, All preferred. *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["Observables`", "Observables.m"];

Start["MSSM"];

(* the code generation loads these files only when it writes the observables *)
Get[FileNameJoin@{"meta", "Observables", #, "FlexibleSUSY.m"}]& /@ {"BrLTo3L", "LToLConversion"};

leptonic = FlexibleSUSY`Private`LeptonicCoefficientsObservable;
semileptonic = FlexibleSUSY`Private`SemileptonicCoefficientsObservable;
block[obs__] := {{FlexibleSUSYLowEnergy, MapIndexed[{First@#2, #1}&, {obs}]}};

threeL[con_, n_] := FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, con, n];
conv[con_, n_] := FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, con, n];

Block[{FlexibleSUSY`FSFeynArtsAvailable = True, FlexibleSUSY`FSFormCalcAvailable = True},

Print["testing the same loop order ..."];

(* one-loop BrLTo3L contains the quark loop of the tree-level semileptonic
   coefficients already: they aren't taken *)
With[{b = block[threeL[All, 1], conv[All, 0]]},
   TestEquality[semileptonic[b, Fe, 1], None];
   TestEquality[FlexibleSUSY`Private`SemileptonicCoefficientsCall[b, Fe, 1], ""];
   TestEquality[List @@ semileptonic[b, Fe, 0][[{4, 5}]], {All, 0}];
   TestEquality[leptonic[b, Fe, 0], None];
   TestEquality[leptonic[b, Fe, 1] =!= None, True];
];

With[{b = block[threeL[All, 0], conv[All, 1]]},
   TestEquality[leptonic[b, Fe, 1], None];
   TestEquality[FlexibleSUSY`Private`LeptonicCoefficientsCall[b, Fe, 1], ""];
   TestEquality[semileptonic[b, Fe, 0], None];
];

Print["testing the choice among several requests ..."];

With[{b = block[threeL[All, 1], conv[Penguins, 1], conv[All, 1], conv[All, 0]]},
   TestEquality[List @@ semileptonic[b, Fe, 1][[{4, 5}]], {All, 1}];
   TestEquality[List @@ semileptonic[b, Fe, 0][[{4, 5}]], {All, 0}];
];

With[{b = block[threeL[Penguins, 1], conv[All, 1]]},
   TestEquality[List @@ leptonic[b, Fe, 1][[{3, 4}]], {Penguins, 1}];
];

];

PrintTestSummary[];
