(* An exception in a function of the LibraryLink interface must give a
   message with a defined text and $Failed (or LibraryFunctionError for
   the functions called without a link), and must not reach the kernel. *)

Needs["TestSuite`", "TestSuite.m"];

Get["models/SM/SM_librarylink.m"];

unknownHandle = 999;

(* evaluates expr and returns {result, whether the message was given} *)
SetAttributes[resultAndMessage, HoldAll];
resultAndMessage[expr_, message_] :=
    Module[{result = $Aborted, given},
           given = Quiet[Check[result = expr; False, True, {message}], {message}];
           {result, given}
          ];

SetAttributes[testUnknownHandle, HoldFirst];
testUnknownHandle[function_] := (
    TestEquality[Head[function], LibraryFunction];
    TestEquality[Head[MessageName[function, "error"]], String];
    TestEquality[
       resultAndMessage[function[unknownHandle], MessageName[function, "error"]],
       {$Failed, True}];
);

testUnknownHandle[FSSMGetSettings];
testUnknownHandle[FSSMGetFDSettings];
testUnknownHandle[FSSMGetSMInputParameters];
testUnknownHandle[FSSMGetInputParameters];
testUnknownHandle[FSSMGetProblems];
testUnknownHandle[FSSMGetWarnings];
testUnknownHandle[FSSMToSLHA];
testUnknownHandle[FSSMCalculateSpectrum];
testUnknownHandle[FSSMCalculateObservables];
testUnknownHandle[FSSMCalculateDecays];
testUnknownHandle[FSSMCalculateNormalizedEffectiveCouplings];
testUnknownHandle[FSSMCalculateUnitarity];

(* arguments of the wrong type *)
SetAttributes[testWrongHandleType, HoldFirst];
testWrongHandleType[function_, args___] :=
    TestEquality[
       resultAndMessage[function[#, args], MessageName[function, "error"]],
       {$Failed, True}]& /@ {notAHandle, "0", 0.4, 10^30};

testWrongHandleType[FSSMGetSettings];
testWrongHandleType[FSSMGetFDSettings];
testWrongHandleType[FSSMGetSMInputParameters];
testWrongHandleType[FSSMGetInputParameters];
testWrongHandleType[FSSMGetProblems];
testWrongHandleType[FSSMGetWarnings];
testWrongHandleType[FSSMToSLHA];
testWrongHandleType[FSSMCalculateSpectrum];
testWrongHandleType[FSSMCalculateObservables];
testWrongHandleType[FSSMCalculateDecays];
testWrongHandleType[FSSMCalculateNormalizedEffectiveCouplings];
testWrongHandleType[FSSMCalculateUnitarity];
testWrongHandleType[FSSMCallLilith, "path"];
testWrongHandleType[FSSMCallHiggsTools, "path", "path"];

(* path of the wrong type *)
TestEquality[resultAndMessage[FSSMCallLilith[unknownHandle, 1], FSSMCallLilith::error],
             {$Failed, True}];
TestEquality[resultAndMessage[FSSMCallHiggsTools[unknownHandle, 1, 2], FSSMCallHiggsTools::error],
             {$Failed, True}];

(* functions called without a link: wrong number of parameters *)
TestEquality[Head[Quiet[FSSMOpenHandleLib[{1., 2.}]]], LibraryFunctionError];
TestEquality[Head[Quiet[FSSMSetLib[unknownHandle, {1., 2.}]]], LibraryFunctionError];

(* the interface still works after the errors *)
handle = FSSMOpenHandle[
   fsSettings -> { calculateStandardModelMasses -> 1 },
   fsModelParameters -> { LambdaIN -> 0.2, Qin -> 173.3, QEWSB -> 173.3 }
];

(* no spectrum calculated yet *)
TestEquality[resultAndMessage[FSSMToSLHA[handle], FSSMToSLHA::error], {$Failed, True}];

TestEquality[Head[FSSMCalculateSpectrum[handle]], List];
TestEquality[Head[FSSMToSLHA[handle]], String];

(* a point with a problem: its messages and $Failed, no spectrum *)
FSSMSet[handle, fsModelParameters -> { LambdaIN -> -0.2 }];
TestEquality[
   resultAndMessage[FSSMCalculateSpectrum[handle], FSSMCalculateSpectrum::error],
   {$Failed, True}];

FSSMCloseHandle[handle];

PrintTestSummary[];
