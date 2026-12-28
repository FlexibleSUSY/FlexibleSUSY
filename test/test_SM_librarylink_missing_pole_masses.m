(* FSSMCalculateDecays needs the SM and BSM pole masses.  If they are
   switched off, it calculates the spectrum again.  This must keep the
   observables and unitarity constraints calculated before, and must not
   change the FlexibleDecay settings of the handle.  The observables of the
   SM are 0, so test_CMSSM_librarylink.m checks that they are kept. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/SM/SM_librarylink.m"];

(* lines of an SLHA block, without the header *)
blockLines[slha_String, name_String] :=
    Module[{lines = StringSplit[slha, "\n"], start},
           start = FirstPosition[lines, l_String /; StringStartsQ[l, "Block " <> name]];
           If[MissingQ[start], Return[{}, Module]];
           TakeWhile[Drop[lines, First[start]], !StringStartsQ[#, "Block " | "DECAY"]&]
          ];

run[smMasses_, bsmMasses_] :=
    Module[{handle, before, after, fdBefore, fdAfter, settings, decays, stream, messages},
           handle = FSSMOpenHandle[
              fsSettings -> {
                 calculateStandardModelMasses -> smMasses,
                 calculateBSMMasses -> bsmMasses
              },
              fsModelParameters -> { LambdaIN -> 0.25, Qin -> 1000, QEWSB -> 173.34 }
           ];
           FSSMCalculateSpectrum[handle];
           FSSMCalculateObservables[handle];
           FSSMCalculateUnitarity[handle];
           before = FSSMToSLHA[handle];
           fdBefore = FSSMGetFDSettings[handle];
           stream = OpenWrite[PageWidth -> Infinity];
           Block[{$Messages = {stream}}, decays = FSSMCalculateDecays[handle]];
           messages = ReadString[Close[stream]] /. EndOfFile -> "";
           after = FSSMToSLHA[handle];
           fdAfter = FSSMGetFDSettings[handle];
           settings = FSSMGetSettings[handle];
           FSSMCloseHandle[handle];
           {before, after, settings, fdBefore, fdAfter, decays, messages}
          ];

Do[
   {before, after, settings, fdBefore, fdAfter, decays, messages} = run @@ masses;

   TestEquality[MatchQ[decays, {SM -> _List}], True];

   TestEquality[blockLines[before, "FlexibleSUSYUnitarity"] === {}, False];
   TestEquality[blockLines[after, "FlexibleSUSYUnitarity"],
                blockLines[before, "FlexibleSUSYUnitarity"]];

   TestEquality[fdAfter, fdBefore];
   TestEquality[calculateStandardModelMasses /. settings, 1];
   TestEquality[calculateBSMMasses /. settings, 1];
   (* the spectrum is only calculated again if a pole mass was missing *)
   TestEquality[StringContainsQ[messages, "calculated again"], masses =!= {1, 1}];
   ,
   {masses, {{1, 1}, {0, 1}, {1, 0}, {0, 0}}}
];

PrintTestSummary[];
