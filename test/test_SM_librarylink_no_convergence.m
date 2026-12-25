(* FSSMToSLHA must list a missing convergence of the solver in SPINFO,
   and write the spectrum of such a point only if the output is forced. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/SM/SM_librarylink.m"];

slhaOutput[iterations_, force_] :=
    Module[{handle, slha},
           handle = FSSMOpenHandle[
              fsSettings -> {
                 precisionGoal -> 1.*^-8,
                 maxIterations -> iterations,
                 forceOutput -> force,
                 calculateStandardModelMasses -> 1
              },
              fsModelParameters -> { LambdaIN -> 0.25, Qin -> 1000, QEWSB -> 173.34 }
           ];
           Quiet[FSSMCalculateSpectrum[handle]];
           slha = FSSMToSLHA[handle];
           FSSMCloseHandle[handle];
           slha
          ];

hasNoConvergence[slha_String] := StringContainsQ[slha, "no convergence"];
hasSpectrum[slha_String] := StringContainsQ[slha, "Block MASS"];

converged = slhaOutput[0, 0];
TestEquality[hasNoConvergence[converged], False];
TestEquality[hasSpectrum[converged], True];

notConverged = slhaOutput[1, 0];
TestEquality[hasNoConvergence[notConverged], True];
TestEquality[hasSpectrum[notConverged], False];

forced = slhaOutput[1, 1];
TestEquality[hasNoConvergence[forced], True];
TestEquality[hasSpectrum[forced], True];

PrintTestSummary[];
