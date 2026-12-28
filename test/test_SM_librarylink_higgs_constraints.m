(* FSSMCallHiggsTools and FSSMCallLilith must use the normalized effective
   couplings of the current decays.  They give an error before the decays,
   and after decays calculated without callHiggsTools/callLilith (which
   then don't collect the couplings and invisible widths).  Otherwise
   they calculate the couplings themselves if
   FSSMCalculateNormalizedEffectiveCouplings wasn't called, with the same
   result.  Before this was fixed, they passed an empty list of Higgs
   bosons to HiggsTools and Lilith without a warning.

   HiggsTools needs HIGGSBOUNDS_DATASET and HIGGSSIGNALS_DATASET, Lilith
   needs LILITH_DATABASE; tools without them are skipped. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/SM/SM_librarylink.m"];

configH = Import["config/config.h", "Text"];
enabledQ[tool_String] := StringContainsQ[configH, "#define ENABLE_" <> tool <> " 1"];

libraryNumber = Which[enabledQ["COLLIER"], 1, enabledQ["LOOPTOOLS"], 2, True, 0];

hb = Environment["HIGGSBOUNDS_DATASET"];
hs = Environment["HIGGSSIGNALS_DATASET"];
ll = Environment["LILITH_DATABASE"];

haveHiggsTools = enabledQ["HIGGSTOOLS"] && StringQ[hb] && StringQ[hs];
haveLilith = enabledQ["LILITH"] && StringQ[ll];

handle = FSSMOpenHandle[
   fsSettings -> { calculateStandardModelMasses -> 1, loopLibrary -> libraryNumber },
   fsModelParameters -> { LambdaIN -> 0.192, Qin -> 1000, QEWSB -> 173.34 }
];

callHiggsTools[] := FSSMCallHiggsTools[handle, hs, hb];
callLilith[] := FSSMCallLilith[handle, ll];
failsQ[f_] := Quiet[f[]] === $Failed;

FSSMCalculateSpectrum[handle];

(* no decays yet *)
TestEquality[Quiet[FSSMCalculateNormalizedEffectiveCouplings[handle]], $Failed];
If[haveHiggsTools,
   TestEquality[failsQ[callHiggsTools], True];
   TestEquality[
      Quiet[Check[callHiggsTools[], "error", {FSSMCallHiggsTools::error}],
            {FSSMCallHiggsTools::error}],
      "error"];
];
If[haveLilith, TestEquality[failsQ[callLilith], True]];

(* decays with the default settings: no effective couplings collected *)
FSSMCalculateDecays[handle];
TestEquality[Quiet[FSSMCalculateNormalizedEffectiveCouplings[handle]], $Failed];
If[haveHiggsTools, TestEquality[failsQ[callHiggsTools], True]];
If[haveLilith, TestEquality[failsQ[callLilith], True]];

(* FSSMSet discards the spectrum *)
FSSMSet[handle, fdSettings -> { callHiggsTools -> 1, callLilith -> 1 }];
FSSMCalculateSpectrum[handle];
FSSMCalculateDecays[handle];

(* HiggsSignals chi^2 of an SM point is close to the SM one; with no Higgs
   boson it was about 10 times larger *)
hsChi2[res_] := {chi2, chi2SM} /. First[SM /. res];
(* Lilith's chi^2 differs between calls with the same input by ~1e-10 *)
llChi2[res_] := chi2 /. (SM /. res);

If[libraryNumber == 0,
   Print["no COLLIER or LoopTools: HiggsTools and Lilith must give an error"];
   If[haveHiggsTools, TestEquality[failsQ[callHiggsTools], True]];
   If[haveLilith, TestEquality[failsQ[callLilith], True]];
   ,
   (* couplings calculated by the call itself *)
   htAuto = If[haveHiggsTools, callHiggsTools[], None];
   llAuto = If[haveLilith, callLilith[], None];

   effc = FSSMCalculateNormalizedEffectiveCouplings[handle];
   TestNonEquality[effc, $Failed];
   TestNonEquality[SM /. effc, {}];

   If[haveHiggsTools,
      Print["testing HiggsTools: ", InputForm[htAuto]];
      TestNonEquality[htAuto, $Failed];
      TestEquality[htAuto, callHiggsTools[]];
      With[{c = hsChi2[htAuto]},
         TestCloseRel[c[[1]], c[[2]], 0.1];
      ];
   ];
   If[haveLilith,
      Print["testing Lilith: ", InputForm[llAuto]];
      TestNonEquality[llAuto, $Failed];
      TestNonEquality[SM /. llAuto, {}];
      TestCloseRel[llChi2[llAuto], llChi2[callLilith[]], 1*^-6];
   ];

   (* new decays: the couplings are calculated again *)
   FSSMCalculateDecays[handle];
   If[haveHiggsTools, TestEquality[callHiggsTools[], htAuto]];
   If[haveLilith, TestCloseRel[llChi2[callLilith[]], llChi2[llAuto], 1*^-6]];
];

FSSMCloseHandle[handle];

PrintTestSummary[];
