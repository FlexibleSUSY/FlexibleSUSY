(* Loads a SARAH model in a scratch output directory and prints the
   checks needed before FlexibleSUSY can use it.  Run from the root of
   a FlexibleSUSY checkout:

     math -script .claude/skills/create-model/check_sarah_model.m <SARAH model> [<sub-model>]

   The model is searched in sarah/ and in SARAH's Models/ directory, as
   during code generation.  The checkout's Output/ is not touched. *)

(* arguments after the script name (math -script does not set
   $ScriptCommandLine) *)
args = Module[{scriptArgPosition = Position[$CommandLine, "-script"]},
   If[scriptArgPosition === {}, {}, Drop[$CommandLine, scriptArgPosition[[1, 1]] + 1]]];
If[Length[args] < 1,
   Print["Usage: math -script check_sarah_model.m <SARAH model> [<sub-model>]"];
   Quit[1]];

Needs["SARAH`"];

workingDirectory = Directory[];
SARAH`SARAH[OutputDirectory] = CreateDirectory[];
SARAH`SARAH[InputDirectories] = {
    FileNameJoin[{workingDirectory, "sarah"}],
    ToFileName[{$sarahDir, "Models"}]
};
Print["Scratch SARAH output directory: ", SARAH`SARAH[OutputDirectory]];

(* messages during Start (anomalies, charge or Lorentz violating terms,
   missing definitions) are SARAH's model checks *)
Start @@ args;

Print["\n===== Eigenstates ====="];
Print["NameOfStates: ", SARAH`NameOfStates];

ewsbFields = First /@ SARAH`ParticleDefinitions[SARAH`EWSB];

Print["\n===== Fields of the EWSB eigenstates ====="];
Print[InputForm[ewsbFields]];

(* FlexibleSUSY needs the SM-like VEV (SARAH`VEVSM, the parameter with
   Description -> "EW-VEV") defined through the model's VEVs, e.g.
   DependenceSPheno -> Sqrt[v1^2 + v2^2]; otherwise it determines the
   weak mixing angle from the W mass instead of G_F, without a warning *)
Print["\n===== SM-like VEV ====="];
Print["VEVSM: ", InputForm[SARAH`VEVSM]];
Print["definition: ", InputForm[Cases[ParameterDefinitions, {SARAH`VEVSM, def_} :> def]]];

Print["\n===== Massless fields ====="];
Print[InputForm[SARAH`Massless[SARAH`EWSB]]];

Print["\n===== Tree-level tadpole equations ====="];
Print[InputForm[SARAH`TadpoleEquations[SARAH`EWSB]]];

Print["\n===== Tree-level mass matrices ====="];
Do[With[{m = Block[{Print}, Quiet[SARAH`MassMatrix[f]]]},
        If[m =!= Null && FreeQ[m, SARAH`MassMatrix],
           Print[InputForm[f], ": ", InputForm[m]]]],
   {f, ewsbFields}];

(* vertices: messages such as Vertex::ChargeViolating only appear here *)
Print["\n===== Vertex lists ====="];
SARAH`MakeVertexList[SARAH`EWSB];
Print["Vertex lists done."];

Print["\n===== Global symmetries ====="];
Print[InputForm[SARAH`Global]];

Print["\nDone."];
