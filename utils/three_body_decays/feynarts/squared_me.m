(* Computes the spin-summed |M|^2 of X0 -> X1 f fbar in the toy model
   Toy3Body.mod with FeynArts/FormCalc and saves it to outFile.

   usage: math -run 'faDir = "<FeynArts dir>"; fcDir = "<FormCalc dir>";
                     outFile = "<output file>"; Get["squared_me.m"]; Quit[]'
   FormCalc's Linux-x86-64 directory must be in PATH (ReadForm, form). *)

here = DirectoryName[$InputFileName];
PrependTo[$Path, faDir];
PrependTo[$Path, fcDir];

Needs["FeynArts`"];
Needs["FormCalc`"];

SetOptions[DeclareProcess, Invariants -> False, MomElim -> False];

tops = CreateTopologies[0, 1 -> 3];
ins = InsertFields[tops, F[1] -> {F[2], F[3], -F[3]},
                   Model -> FileNameJoin[{here, "Toy3Body"}],
                   GenericModel -> "Lorentz"];
Print["number of diagrams: ", Length[DiagramExtract[ins, All]]];
(* keep GaugeXi (the default sets it to 1); the toy model has no Goldstone boson *)
amps = CreateFeynAmp[ins, GaugeRules -> {}];
res = CalcFeynAmp[amps, FermionChains -> Chiral, Dimension -> 4];

(* unpolarized: sum over all helicities *)
_Hel = 0;
hel = HelicityME[res, res];
(* FormCalc 9.10 returns {sum of FF[m] FFC[mc] Mat[m, mc], definitions of FF and FFC} *)
{sq, ffdefs} = SquaredME[res];
full = sq /. hel /. ffdefs //. Subexpr[] //. Abbr[];
full = full /. FormCalc`Private`SumOver[__] -> 1;

Put[full, outFile];
Print["remaining heads: ",
      Union[Cases[full, h_[___] /; !MemberQ[{Times, Plus, Power, Complex, Rational}, h] :> h,
                  {0, Infinity}, Heads -> False]]];
If[FreeQ[full, GaugeXi], Print["Error: GaugeXi was set"]; Quit[1]];
