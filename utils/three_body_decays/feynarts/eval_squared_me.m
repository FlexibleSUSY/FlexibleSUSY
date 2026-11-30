(* Evaluates the |M|^2 saved by squared_me.m at the points of a file written
   by check_feynarts.py (a list of replacement rules per point) and writes
   one number per line, in unitary gauge (GaugeXi[V] -> 10^30, 50 digits;
   GaugeXi[S] -> 1, as FeynArts keeps a gauge parameter in every scalar
   propagator when GaugeRules -> {}).

   usage: math -run 'sqFile = "..."; pointsFile = "..."; outFile = "...";
                     Get["eval_squared_me.m"]; Quit[]' *)

sq = Get[sqFile];
If[!ValueQ[gaugeXi], gaugeXi = 10^30];
points = Get[pointsFile];

Pair[k[i_], k[j_]] := mom[i] . metric . mom[j];
metric = DiagonalMatrix[{1, -1, -1, -1}];
Eps[__] := 0; (* only three independent momenta *)
Den[x_, y_] := 1/(x - y);

(* the inputs are raised to 50 digits before they are inserted, as the
   unitary-gauge limit cancels terms of order GaugeXi *)
value[rules0_] :=
    Block[{mom, rules = SetPrecision[rules0, 50]},
          Do[mom[i] = Lookup[rules, "k" <> ToString[i]], {i, 4}];
          N[sq /. {GaugeXi[V[_]] -> gaugeXi, GaugeXi[S[_]] -> 1} /.
                Join[(* FormCalc writes squared masses as M2 symbols, e.g. MZ2 *)
                     Flatten[{Symbol["Global`" <> #] -> rules[#],
                              Symbol["Global`" <> # <> "2"] -> rules[#]^2}& /@
                             {"MX0", "MX1", "MF", "MS", "MSt", "MZ"}],
                     (Symbol["Global`" <> #] -> rules[#])& /@
                       {"a", "b", "a1", "b1", "c", "y", "g", "gL", "gR"}], 20]
         ];

results = value /@ points;
If[!VectorQ[results, NumericQ],
   Print["not numeric: ", Short[Select[results, !NumericQ[#]&]]];
   Quit[1]];
Export[outFile, {Re[#], Im[#]}& /@ results, "Table"];
