(* FSSMToSLHA must list a missing convergence of the solver in SPINFO,
   and write the spectrum of such a point only if the output is forced.
   The same holds for the unitarity constraints, and FSSMCalculateDecays
   must not calculate the decays of such a point (bug 403), nor
   FSSMCalculateObservables and FSSMCalculateUnitarity their results. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/SM/SM_librarylink.m"];

openHandle[iterations_, force_, smMasses_:1] :=
    FSSMOpenHandle[
       fsSettings -> {
          precisionGoal -> 1.*^-8,
          maxIterations -> iterations,
          forceOutput -> force,
          calculateStandardModelMasses -> smMasses
       },
       fsModelParameters -> { LambdaIN -> 0.25, Qin -> 1000, QEWSB -> 173.34 }
    ];

slhaOutput[iterations_, force_] :=
    Module[{handle, slha},
           handle = openHandle[iterations, force];
           Quiet[FSSMCalculateSpectrum[handle]];
           (* enough for the unitarity block, without the observables (bug 428) *)
           Quiet[FSSMCalculateUnitarity[handle]];
           slha = FSSMToSLHA[handle];
           FSSMCloseHandle[handle];
           slha
          ];

hasNoConvergence[slha_String] := StringContainsQ[slha, "no convergence"];
hasSpectrum[slha_String] := StringContainsQ[slha, "Block MASS"];
hasUnitarity[slha_String] := StringContainsQ[slha, "Block FlexibleSUSYUnitarity"];
hasDecays[slha_String] := StringContainsQ[slha, RegularExpression["(?m)^DECAY"]];

(* the decays weren't calculated because of the problem of the spectrum; the
   decays of such a point can also fail themselves, with another message *)
isRejected[messages_String] :=
    StringContainsQ[messages, "FSSMCalculateDecays::error"] &&
    StringContainsQ[messages, "The spectrum is invalid"] &&
    StringContainsQ[messages, "no convergence"];

(* {result of FSSMCalculateDecays, its messages, SLHA output} *)
decaysOutput[iterations_, force_, smMasses_:1] :=
    Module[{handle, decays, stream, messages, slha},
           handle = openHandle[iterations, force, smMasses];
           Quiet[FSSMCalculateSpectrum[handle]];
           stream = OpenWrite[PageWidth -> Infinity];
           Block[{$Messages = {stream}}, decays = FSSMCalculateDecays[handle]];
           messages = ReadString[Close[stream]] /. EndOfFile -> "";
           slha = FSSMToSLHA[handle];
           FSSMCloseHandle[handle];
           {decays, messages, slha}
          ];

converged = slhaOutput[0, 0];
TestEquality[hasNoConvergence[converged], False];
TestEquality[hasSpectrum[converged], True];
TestEquality[hasUnitarity[converged], True];
(*no unitarity block if only the observables were calculated*)handle =
   openHandle[0, 0];
FSSMCalculateSpectrum[handle];
FSSMCalculateObservables[handle];
TestEquality[hasUnitarity[FSSMToSLHA[handle]], False];
FSSMCloseHandle[handle];

(* no DECAY blocks with zero width if the decays weren't calculated *)
TestEquality[hasDecays[converged], False];

notConverged = slhaOutput[1, 0];
TestEquality[hasNoConvergence[notConverged], True];
TestEquality[hasSpectrum[notConverged], False];
TestEquality[hasUnitarity[notConverged], False];

forced = slhaOutput[1, 1];
TestEquality[hasNoConvergence[forced], True];
TestEquality[hasSpectrum[forced], True];
TestEquality[hasUnitarity[forced], True];

{decays, messages, slha} = decaysOutput[0, 0];
TestEquality[MatchQ[decays, {SM -> _List}], True];
TestEquality[isRejected[messages], False];
TestEquality[hasDecays[slha], True];

{decays, messages, slha} = decaysOutput[1, 0];
TestEquality[decays, $Failed];
TestEquality[isRejected[messages], True];
TestEquality[hasDecays[slha], False];

(* the same with the SM masses switched off *)
{decays, messages, slha} = decaysOutput[1, 0, 0];
TestEquality[decays, $Failed];
TestEquality[isRejected[messages], True];
TestEquality[hasDecays[slha], False];

{decays, messages, slha} = decaysOutput[1, 1];
TestEquality[MatchQ[decays, {SM -> _List}], True];
TestEquality[isRejected[messages], False];
TestEquality[hasDecays[slha], True];

(* {result, messages} of FSSMCalculateObservables or FSSMCalculateUnitarity *)
calculate[function_, iterations_, force_] :=
    Module[{handle, result, stream, messages},
           handle = openHandle[iterations, force];
           Quiet[FSSMCalculateSpectrum[handle]];
           stream = OpenWrite[PageWidth -> Infinity];
           Block[{$Messages = {stream}}, result = function[handle]];
           messages = ReadString[Close[stream]] /. EndOfFile -> "";
           FSSMCloseHandle[handle];
           {result, messages}
          ];

Do[
   {result, messages} = calculate[function, 0, 0];
   TestEquality[MatchQ[result, {SM -> _List}], True];
   TestEquality[StringContainsQ[messages, "The spectrum is invalid"], False];

   {result, messages} = calculate[function, 1, 0];
   TestEquality[result, $Failed];
   TestEquality[StringContainsQ[messages, "The spectrum is invalid"], True];
   TestEquality[StringContainsQ[messages, "no convergence"], True];

   {result, messages} = calculate[function, 1, 1];
   TestEquality[MatchQ[result, {SM -> _List}], True];
   TestEquality[StringContainsQ[messages, "The spectrum is invalid"], False];
   ,
   {function, {FSSMCalculateObservables, FSSMCalculateUnitarity}}
];

PrintTestSummary[];
