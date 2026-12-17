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

(* Reports assignments to variables that a function doesn't localize, e.g. a For
   loop counter missing from the Module list.  Such a variable is a symbol shared
   by the whole package context, so a nested call that uses the same name
   overwrites the caller's value.

   Usage: utils/wl-leaks.sh (checks the changed lines), or directly:
      WL_LEAKS_FILES="meta/A.m meta/B.m" wolfram -noprompt -run 'Get["utils/wl-leaks.wl"]; Exit[]'

   Output, one line per finding:
      <file>:<line>: <function> assigns <symbol> [state]
      <file>:<line>: <function> defines <function2>
      <file>:<line>: <symbol> (leaked by <function>) is also read unlocalized in <function3>:<line>, ...
   "[state]" marks symbols that are also assigned at the top level of the file
   (package state, usually intended).  "defines" is a function defined globally
   inside another one.  The third form shows whether localizing a symbol can
   change the behaviour: another function that reads it without assigning it
   first relies on the leak.

   The file is parsed with CodeParser.  Inside each top-level definition
   (f[...] := ..., f[...] = ...) it tracks the symbols localized by
   Module/Block/With/DynamicModule, Function, the iterators of Table/Do/Sum/...,
   and the pattern names of the definition and of inner rules and definitions.
   Assignments (=, :=, ++, +=, AppendTo, ..., also in For) to a symbol without
   context that isn't localized are reported.  Top-level statements are package
   state and not checked.  Dynamic scoping (a variable localized by Block in the
   caller) is reported too; check each finding. *)

Begin["WLLeaks`"];

Needs["CodeParser`"];

sym[LeafNode[Symbol, s_String, _]] := s;
sym[_] := None;

headName[CallNode[h_, _, _]] := sym[h];
headName[_] := None;

lineOf[node_] := Replace[Lookup[Last[node], Source, {{0, 0}}], {{l_, _}, _} :> l];

(* pattern names inside a left-hand side *)
patternNames[node_] :=
   Cases[node, CallNode[LeafNode[Symbol, "Pattern", _], {LeafNode[Symbol, s_String, _], ___}, _] :> s,
         {0, Infinity}];

(* variables of a Module/Block/With list *)
scopeVars[CallNode[LeafNode[Symbol, "List", _], vars_List, _]] :=
   DeleteCases[Replace[vars, {
      LeafNode[Symbol, s_String, _] :> s,
      CallNode[LeafNode[Symbol, "Set" | "SetDelayed", _], {LeafNode[Symbol, s_String, _], _}, _] :> s,
      _ -> None}, {1}], None];
scopeVars[LeafNode[Symbol, s_String, _]] := {s};
scopeVars[_] := {};

scopingHeads = "Module" | "Block" | "With" | "DynamicModule";
iteratorHeads = "Table" | "Do" | "Sum" | "Product" | "ParallelTable" | "ParallelDo" |
                "ParallelSum" | "NSum" | "Array";
assignHeads = "Set" | "SetDelayed" | "AddTo" | "SubtractFrom" | "TimesBy" | "DivideBy" |
              "AppendTo" | "PrependTo" | "Increment" | "Decrement" | "PreIncrement" |
              "PreDecrement" | "AssociateTo" | "KeyDropFrom" | "Unset" | "ApplyTo";

findings = {};
reads = {};

(* one line on stdout; Print would quote the strings in a kernel run with -run *)
emit[args___] := WriteString["stdout", StringJoin[ToString /@ {args}], "\n"];
report[s_String, node_, what_] :=
   If[!StringContainsQ[s, "`"] && !MemberQ[$local, s],
      AppendTo[findings, {lineOf[node], $function, what, s, $range}]];

(* targets of an assignment *)
checkTarget[t_, node_] := Switch[t,
   LeafNode[Symbol, _, _], report[sym[t], node, "assigns"],
   CallNode[LeafNode[Symbol, "Part", _], {_, ___}, _], checkTarget[First[t[[2]]], node],
   CallNode[LeafNode[Symbol, "List", _], _, _], checkTarget[#, node]& /@ t[[2]],
   _, Null];

walk[node_] := Null;
(* unlocalized reads, to see whether a leaked symbol is read by another function *)
walk[node:LeafNode[Symbol, s_String, _]] :=
   If[!StringContainsQ[s, "`"] && !MemberQ[$local, s],
      AppendTo[reads, {s, $function, lineOf[node]}]];
walk[ContainerNode[_, ch_List, _]] := walk /@ ch;

walk[node:CallNode[h_, args_List, _]] := Module[{hn = sym[h]},
   Which[
      MatchQ[hn, scopingHeads] && Length[args] >= 1,
         (* initializers are evaluated outside the scope *)
         Cases[args[[1, 2]], CallNode[LeafNode[Symbol, "Set" | "SetDelayed", _], {_, init_}, _] :> walk[init]];
         Block[{$local = Join[$local, scopeVars[args[[1]]]]}, walk /@ Rest[args]],
      hn === "Function" && Length[args] >= 2,
         Block[{$local = Join[$local, scopeVars[args[[1]]]]}, walk /@ Rest[args]],
      MatchQ[hn, iteratorHeads] && Length[args] >= 2,
         Block[{$local = Join[$local, DeleteCases[
                   Replace[Rest[args], {CallNode[LeafNode[Symbol, "List", _], {LeafNode[Symbol, s_String, _], ___}, _] :> s,
                                        _ -> None}, {1}], None]]},
            walk /@ args],
      MatchQ[hn, "RuleDelayed" | "Rule" | "Condition"] && Length[args] == 2,
         Block[{$local = Join[$local, patternNames[args[[1]]]]}, walk /@ args],
      MatchQ[hn, "Set" | "SetDelayed" | "UpSet" | "UpSetDelayed" | "TagSetDelayed" | "TagSet"] &&
         MatchQ[args[[1]], CallNode[__]] && !MatchQ[headName[args[[1]]], "Part" | "List"],
         (* inner definition f[x_] := ... or memoization f[x] = ... *)
         If[hn === "SetDelayed" && MatchQ[args[[1, 1]], LeafNode[Symbol, _, _]],
            report[sym[args[[1, 1]]], node, "defines"]];
         Block[{$local = Join[$local, patternNames[args[[1]]]]}, walk /@ Rest[args]],
      MatchQ[hn, assignHeads],
         checkTarget[args[[1]], node]; walk /@ args,
      True,
         walk[h]; walk /@ args
   ]
];

(* symbols assigned at the top level, i.e. package state *)
topLevelAssigned[stmts_] :=
   Union @ Flatten @ Cases[stmts,
      CallNode[LeafNode[Symbol, "Set" | "SetDelayed", _], {t_, _}, _] :>
         Replace[t, {LeafNode[Symbol, s_String, _] :> s,
                     CallNode[LeafNode[Symbol, "List", _], l_, _] :> (sym /@ l), _ -> {}}],
      {0, Infinity}, Heads -> False];

(* CodeParse groups BeginPackage/EndPackage and Begin/End into PackageNode and
   ContextNode *)
topStatements[ContainerNode[_, ch_List, _]] := flattenStatements[ch];
flattenStatements[ch_List] := Flatten[flattenStatement /@ ch];
flattenStatement[(PackageNode | ContextNode)[_, ch_List, _]] := flattenStatements[ch];
flattenStatement[CallNode[LeafNode[Symbol, "CompoundExpression", _], l_List, _]] := flattenStatements[l];
flattenStatement[n_] := {n};

isDefinition[CallNode[LeafNode[Symbol, "SetDelayed" | "Set" | "TagSetDelayed", _], {lhs_CallNode, _} | {_, lhs_CallNode, _}, _]] :=
   !MatchQ[headName[lhs], "Part" | "List" | "MessageName"];
isDefinition[_] := False;

scanFile[file_String] := Module[{ast, stmts, state, defs},
   ast = CodeParse[File[file]];
   stmts = topStatements[ast];
   defs = Select[stmts, isDefinition];
   state = topLevelAssigned[Select[stmts, !isDefinition[#]&]];
   (* top-level f[...] := ...; also count package-level assignments made inside BeginPackage etc. *)
   findings = {}; reads = {};
   Do[
      Block[{$function = ToString[headName[d[[2, -2]]] /. None -> "?"],
             $range = Replace[Lookup[Last[d], Source, {{0,0},{0,0}}], {{a_, _}, {b_, _}} :> {a, b}],
             $local = patternNames[d[[2, -2]]]},
         walk /@ d[[2, -1 ;; -1]]],
      {d, defs}];
   Module[{},
      Scan[emit[file, ":", #[[1]], ": ", #[[2]], " ", #[[3]], " ", #[[4]],
                 If[MemberQ[state, #[[4]]], " [state]", ""],
                 If[$ranges, " (" <> ToString[#[[5, 1]]] <> "-" <> ToString[#[[5, 2]]] <> ")", ""]]&,
           DeleteDuplicates[findings]];
      (* reads of a leaked (non-state) symbol in other definitions *)
      Scan[Function[f, Module[{other = Select[reads, #[[1]] === f[[4]] && #[[2]] =!= f[[2]]&]},
              If[other =!= {},
                 emit[file, ":", f[[1]], ": ", f[[4]], " (leaked by ", f[[2]], ") is also read unlocalized in ",
                       StringRiffle[DeleteDuplicates[#[[2]] <> ":" <> ToString[#[[3]]]& /@ other], ", "]]]]],
           DeleteDuplicatesBy[Select[findings, #[[3]] === "assigns" && !MemberQ[state, #[[4]]]&], {#[[2]], #[[4]]}&]]];
];

$local = {}; $function = ""; $range = {0, 0};
$ranges = Environment["WL_LEAKS_RANGES"] === "1";
Scan[scanFile, StringSplit[Replace[Environment["WL_LEAKS_FILES"], $Failed -> ""]]];

End[];
