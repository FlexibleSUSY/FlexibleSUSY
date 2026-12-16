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

(* The flavour observables (DLToDLCoefficients, DeltaF2, BrPToLNu, BrLToLP) are
   returned by FSCMSSMCKMCalculateObservables with the keys as written in
   the model file, and agree with the FWCOEF, IMFWCOEF and
   FlexibleSUSYLowEnergy blocks of the SLHA output of the same handle. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/CMSSMCKM/CMSSMCKM_librarylink.m"];

m0 = 125; m12 = 500;

handle = FSCMSSMCKMOpenHandle[
    fsSettings -> {
        calculateStandardModelMasses -> 0,
        poleMassLoopOrder -> 2,
        ewsbLoopOrder -> 2,
        betaFunctionLoopOrder -> 2,
        thresholdCorrectionsLoopOrder -> 1,
        (* COLLIER: the one-loop four-fermion coefficients need the
           tensor coefficients C_i, D_i, ..., which softsusy doesn't have *)
        loopLibrary -> 1
    },
    fsSMParameters -> {
        (* CKM matrix with a CP phase, so that the coefficients are complex *)
        CKMTheta12 -> 0.2292, CKMTheta13 -> 0.00399,
        CKMTheta23 -> 0.04224, CKMDelta -> 0.995
    },
    fsModelParameters -> {
        TanBeta -> 10, SignMu -> 1,
        mHd2IN -> m0^2, mHu2IN -> m0^2,
        mq2Input -> m0^2 IdentityMatrix[3],
        ml2Input -> m0^2 IdentityMatrix[3],
        md2Input -> m0^2 IdentityMatrix[3],
        mu2Input -> m0^2 IdentityMatrix[3],
        me2Input -> m0^2 IdentityMatrix[3],
        MassBInput -> m12, MassWBInput -> m12, MassGInput -> m12
    }
];

FSCMSSMCKMCalculateSpectrum[handle];
obsML = FSCMSSMCKMCalculateObservables[handle];
slha  = FSCMSSMCKMToSLHA[handle];

FSCMSSMCKMCloseHandle[handle];

Print["Checking the form of the observables"];

TestEquality[MatchQ[obsML, {CMSSMCKM -> {__Rule}}], True];

obsML = CMSSMCKM /. obsML;

bsmumu = FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fe[2]} -> {Fd[2], Fe[2]}, {Vectors, Scalars, Boxes}, {0, 1}];
bsnunu = FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fv[1]} -> {Fd[2], Fv[1]}, {Vectors, Scalars, Boxes}, {0, 1}];
bsmix  = FlexibleSUSYObservable`DeltaF2[Fd[3] -> Fd[2], {Vectors, Scalars, Boxes}, {0, 1}];
pimunu = FlexibleSUSYObservable`BrPToLNu[{Fu[1], Fd[1]}, Fe[2], {Vectors, Scalars}];
taumupi = FlexibleSUSYObservable`BrLToLP[Fe[3] -> Fe[2], {Vectors, Scalars, Boxes}, {0, 1}];

TestEquality[Keys[bsmumu /. obsML],
             {"C7", "C7p", "C8", "C8p", "C9", "C9p", "C10", "C10p", "CS", "CSp", "CP", "CPp"}];
TestEquality[Keys[bsnunu /. obsML], {"CL", "CR"}];
TestEquality[Keys[bsmix /. obsML],
             {"CVLL", "CVRR", "CVLR", "CSLL", "CSRR", "CSLR", "CTLL", "CTRR"}];
TestEquality[NumericQ[pimunu /. obsML], True];
TestEquality[NumericQ[taumupi /. obsML], True];
TestEquality[MemberQ[Values[bsmumu /. obsML], _Complex], True];

Print["Comparing the observables to the SLHA output"];

(* entries {code1, code2, value} of an FWCOEF-like block *)
ReadFWCOEF[str_String, block_String] :=
    Module[{lines, inBlock = False, result = {}},
       lines = StringSplit[str, "\n"];
       Do[
          If[StringMatchQ[l, "Block " ~~ ___, IgnoreCase -> True],
             inBlock = StringMatchQ[l, "Block " <> block <> " " ~~ ___, IgnoreCase -> True];
             Continue[]
          ];
          If[inBlock,
             With[{w = StringSplit[First[StringSplit[l, "#"], ""]]},
                If[Length[w] >= 5,
                   AppendTo[result, {w[[1]], w[[2]], ToExpression[StringReplace[w[[5]], {"E" -> "*^", "e" -> "*^"}]]}]
                ]
             ]
          ],
          {l, lines}
       ];
       result
    ];

(* entries {index, value} of the block FlexibleSUSYLowEnergy *)
ReadLowEnergy[str_String] :=
    Module[{lines, inBlock = False, result = {}},
       lines = StringSplit[str, "\n"];
       Do[
          If[StringMatchQ[l, "Block " ~~ ___, IgnoreCase -> True],
             inBlock = StringMatchQ[l, "Block FlexibleSUSYLowEnergy" ~~ ___, IgnoreCase -> True];
             Continue[]
          ];
          If[inBlock,
             With[{w = StringSplit[First[StringSplit[l, "#"], ""]]},
                If[Length[w] >= 2,
                   AppendTo[result, ToExpression[w[[1]]] -> ToExpression[StringReplace[w[[2]], {"E" -> "*^", "e" -> "*^"}]]]
                ]
             ]
          ],
          {l, lines}
       ];
       result
    ];

re = ReadFWCOEF[slha, "FWCOEF"];
im = ReadFWCOEF[slha, "IMFWCOEF"];
le = ReadLowEnergy[slha];

FWC[data_, c1_, c2_] := First[Cases[data, {c1, c2, v_} :> v], Missing[]];

delta = 1*^-7;

(* b -> s gamma, b -> s mu mu *)
TestCloseRel[FWC[re, "0305", "4422"], Re["C7" /. (bsmumu /. obsML)], delta];
TestCloseRel[FWC[im, "0305", "4422"], Im["C7" /. (bsmumu /. obsML)], delta];
TestCloseRel[FWC[re, "03051313", "4133"], Re["C9" /. (bsmumu /. obsML)], delta];
TestCloseRel[FWC[re, "03051313", "4137"], Re["C10" /. (bsmumu /. obsML)], delta];
TestCloseRel[FWC[im, "03051313", "4137"], Im["C10" /. (bsmumu /. obsML)], delta];

(* b -> s nu nu: FLHA 2 C_L *)
TestCloseRel[FWC[re, "03051212", "4141"], 2 Re["CL" /. (bsnunu /. obsML)], delta];

(* B_s mixing *)
TestCloseRel[FWC[re, "03050305", "4141"], Re["CVLL" /. (bsmix /. obsML)], delta];
TestCloseRel[FWC[im, "03050305", "4141"], Im["CVLL" /. (bsmix /. obsML)], delta];

(* BR(pi -> mu nu), BR(tau -> mu pi0) *)
TestCloseRel[52 /. le, pimunu /. obsML, delta];
TestCloseRel[68 /. le, taumupi /. obsML, delta];

PrintTestSummary[];
