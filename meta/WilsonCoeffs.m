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

BeginPackage@"WilsonCoeffs`";

{InterfaceToMatching,neglectBasisElements};

Begin["`Private`"];

neglectBasisElements::usage = "
@brief Deletes specified basis elements with not anymore used subexpressions.
@param <npf> npf object to modify.
@param <{Rule[_String,_]..}> operatorBasis list with
{string name,fermion chain multiplication} pairs.
@returns <npf> object";
neglectBasisElements[obj_?NPointFunctions`IsNPointFunction, operatorBasis:{Rule[_String,_]..}]:=
Module[
   {
      basis = Last /@ findFermionChains[NPointFunctions`GetSubexpressions[obj],operatorBasis],
      objNew,positionsToDelete,
      subsOnly = DeleteDuplicates@Cases[#,Alternatives@@(NPointFunctions`GetParticleName@NPointFunctions`GetSubexpressions@obj),Infinity]&
   },
   If[basis === {},Return@obj];
   objNew = ReplaceAll[obj,#->0 &/@ basis];
   positionsToDelete = If[Length@#===1,#[[1]]~Take~3,##&[]] &@ Position[objNew,#] &/@ Complement[NPointFunctions`GetParticleName@NPointFunctions`GetSubexpressions@obj,subsOnly@objNew[[2,1,1]]];
   Delete[objNew,positionsToDelete]
];
SetAttributes[neglectBasisElements,{Locked,Protected}];

InterfaceToMatching[obj_?NPointFunctions`IsNPointFunction, operatorBasis:{Rule[_String,_]}] := obj;
InterfaceToMatching[obj_?NPointFunctions`IsNPointFunction, operatorBasis:{Rule[_String,_]..}] :=
Module[{basis, npf = dropZeroChains@obj},
   basis = findFermionChains[NPointFunctions`GetSubexpressions@npf, operatorBasis];
   removeFermionChains[createNewNPF[npf, basis]]];

dropZeroChains::usage =
"@brief Sets to zero the chains that contain a zero vector, e.g.
P_L g^[k_i k_j mu] (x) g_mu (FormCalc's antisymmetrized products, from boxes with
two vector bosons in the loop) after the external momenta k_i were set to zero.
They are of higher order in the external momenta. Also sets to zero FormCalc's
abbreviations PairN of products of external momenta k_i.k_j (from the tensor
coefficients of such boxes).
@param obj NPointFunction object.
@returns NPointFunction object without such chains.";
dropZeroChains[obj_?NPointFunctions`IsNPointFunction] :=
Module[{zero, npf = obj, subs = NPointFunctions`GetSubexpressions@obj},
   npf[[2, 1, 1]] = npf[[2, 1, 1]] /.
      s_Symbol /; StringMatchQ[SymbolName@s, "Pair" ~~ DigitCharacter..] :> 0;
   zero = Select[subs, !FreeQ[Last@#, NPointFunctions`DiracChain[_, _, ___, 0, ___, _]] &];
   If[zero === {}, Return@npf];
   npf[[2, 1, 1]] = npf[[2, 1, 1]] /. (NPointFunctions`Mat[First@#] -> 0 &/@ zero);
   npf[[2, 2]] = DeleteCases[subs, Alternatives @@ zero];
   npf];

InterfaceToMatching[npf_?NPointFunctions`IsNPointFunction, basis:{__}] :=
npf /. NPointFunctions`GenericSum[{x_}, rest__] :>
       NPointFunctions`GenericSum[FindCoefficients[x, basis], rest];

InterfaceToMatching // Utils`MakeUnknownInputDefinition;

FindCoefficients[expr_, basis:{__}] :=
Module[{res = {}, check},
   AppendTo[res, Coefficient[expr, #]] &/@ basis;

   check = Expand[expr - res.basis];
   If[check =!= 0,
      Utils`FSFancyWarning[ToString@FullForm@check, " remains."];
   ];
   res
];
FindCoefficients // Utils`MakeUnknownInputDefinition;

findFermionChains::usage = "
@brief Searches the FermionChains in the abbreviations rules.
@param subs Substitution rules.
@param chiralBasis Name basis element rules of the form {Rule[_String,_]..}.
@returns List of <string chain name>->NPointFunctions`Mat[F#] pairs.";
findFermionChains[subs:{Rule[_,_]..}, chiralBasis:{Rule[_String,_]..}] :=
Module[{basisPos},
   basisPos = Position[subs, #]& /@ chiralBasis[[All, 2]];
   Table[
      If[basisPos[[i]] === {},
         Utils`FSFancyWarning[chiralBasis[[i,1]], " is zero. ", "It might be expected or accidential."];
         chiralBasis[[i,1]]->NPointFunctions`Mat[],
         (*else*)
         chiralBasis[[i,1]]->NPointFunctions`Mat[Extract[subs,{basisPos[[i,1,1]],basisPos[[i,1,2]]-1}]]
      ],
      {i,Length@basisPos}
   ]
];

createNewNPF::usage =
"@brief Extracts the coefficients for a given basis and NPF object.";
createNewNPF[obj_?NPointFunctions`IsNPointFunction,
   chiralBasis:{Rule[_String,_NPointFunctions`Mat]..}
] :=
Module[
   {
      newSums,
      newNPF=obj
   },
   newSums = extractCoeffs[#,chiralBasis]& /@ NPointFunctions`GetGenericSums[obj];
   newNPF[[2, 1, 1]] = newSums;
   newNPF
];

extractCoeffs::errRemainingExpression =
"Probably missing basis element for fermionic chain. During calculation expression
`1`
was not taken into account appropriately.";
extractCoeffs[
   NPointFunctions`GenericSum[{expr_},sumFields:{__}],
   operators:{Rule[_String,_NPointFunctions`Mat]..}
] :=
Module[
   {
      coefficients = Coefficient[expr, #]& /@ operators[[All,2]],
      check
   },
   check = Expand[expr-coefficients.(operators[[All,2]])];
   If[check=!=0,Utils`AssertOrQuit[False,extractCoeffs::errRemainingExpression,FullForm@check]];
   NPointFunctions`GenericSum[coefficients,sumFields]
];

removeFermionChains::usage =
"@brief Removes DiracChains from the abbreviations rules.";
removeFermionChains[npointExpression_?NPointFunctions`IsNPointFunction] :=
Module[{pos},
   pos = Take[#, 3]& /@ Position[npointExpression, NPointFunctions`DiracChain];
   Delete[npointExpression, pos]
];

End[];
EndPackage[];
