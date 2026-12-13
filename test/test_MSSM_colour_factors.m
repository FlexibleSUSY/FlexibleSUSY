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

(* Tests the colour factors of 1-loop diagrams that CXXDiagrams
   calculates with ColorMath, in the MSSM, against the known SU(3)
   results.  The colour factors are given in SARAH's convention, with
   the Gell-Mann matrices Lam = lambda = 2 t, so that
   lambda^a lambda^a = 4 C_F = 16/3, Tr(lambda^a lambda^b) = 2 delta^ab,
   f^acd f^bcd = C_A delta^ab = 3 delta^ab and
   lambda^b lambda^a lambda^b = -2/3 lambda^a.  A wrong orientation of a
   Kronecker delta or a generator (e.g. lambda^T instead of lambda)
   changes these values. *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["CXXDiagrams`", "CXXDiagrams.m"];

Start["MSSM"];

{susyBetaFunctions, susyBreakingBetaFunctions} =
  FlexibleSUSY`ReadSARAHBetaFunctions[];
allParameters =
  FlexibleSUSY`SetupModelParameters[susyBetaFunctions,
   susyBreakingBetaFunctions];

{massMatrices, Lat$massMatrices} =
  FlexibleSUSY`SetupMassMatrices[allParameters];
FlexibleSUSY`SetupOutputParameters[massMatrices];

(* strips the (uniquely named) colour indices *)
StripColourIndices[expr_] :=
   expr /. {SARAH`Lam[__] -> lam, SARAH`Delta[__] -> delta};

(* colour factors of all diagrams of a topology, keyed by the fields
   of the internal vertices *)
ColourFactors[topology_, externalFields_List] :=
   Module[{nExt = Length[externalFields]},
      Sort[{#[[nExt + 1 ;;]],
            StripColourIndices @ CXXDiagrams`ColorFactorForDiagram[topology, #]}& /@
           CXXDiagrams`FeynmanDiagramsOfType[topology, externalFields]]
   ];

TestColourFactors[topology_, externalFields_List, expected_List] :=
   Module[{actual = ColourFactors[topology, externalFields]},
      TestEquality[Sort[First /@ actual], Sort[First /@ expected]];
      TestEquality[#[[2]], #[[1]] /. expected]& /@ actual;
   ];

(* self-energy: external vertices 1, 2; internal vertices 3, 4 *)
selfEnergy = {{0,0,1,0}, {0,0,0,1}, {1,0,0,2}, {0,1,2,0}};

(* vertex correction: external vertices 1, 2, 3; internal 4, 5, 6 *)
triangle = {{0,0,0,1,0,0}, {0,0,0,0,1,0}, {0,0,0,0,0,1},
            {1,0,0,0,1,1}, {0,1,0,1,0,1}, {0,0,1,1,1,0}};

Print["testing colour factors of quark self-energies ..."];

TestColourFactors[selfEnergy, {1 -> Fd, 2 -> bar[Fd]}, {
   {{Fd, Ah, bar[Fd]}, {bar[Fd], Ah, Fd}} -> delta,
   {{Fd, Chi, conj[Sd]}, {bar[Fd], Chi, Sd}} -> delta,
   {{Fd, Glu, conj[Sd]}, {bar[Fd], Glu, Sd}} -> 16/3 delta,
   {{Fd, hh, bar[Fd]}, {bar[Fd], hh, Fd}} -> delta,
   {{Fd, VG, bar[Fd]}, {bar[Fd], VG, Fd}} -> 16/3 delta,
   {{Fd, VP, bar[Fd]}, {bar[Fd], VP, Fd}} -> delta,
   {{Fd, VZ, bar[Fd]}, {bar[Fd], VZ, Fd}} -> delta,
   {{Fd, bar[Cha], conj[Su]}, {bar[Fd], Cha, Su}} -> delta,
   {{Fd, bar[Fu], conj[Hpm]}, {bar[Fd], Fu, Hpm}} -> delta,
   {{Fd, bar[Fu], conj[VWm]}, {bar[Fd], Fu, VWm}} -> delta
}];

Print["testing colour factors of squark self-energies ..."];

TestColourFactors[selfEnergy, {1 -> Sd, 2 -> conj[Sd]}, {
   {{Sd, Ah, conj[Sd]}, {conj[Sd], Ah, Sd}} -> delta,
   {{Sd, Chi, bar[Fd]}, {conj[Sd], Chi, Fd}} -> delta,
   {{Sd, Glu, bar[Fd]}, {conj[Sd], Glu, Fd}} -> 16/3 delta,
   {{Sd, hh, conj[Sd]}, {conj[Sd], hh, Sd}} -> delta,
   {{Sd, VG, conj[Sd]}, {conj[Sd], VG, Sd}} -> 16/3 delta,
   {{Sd, VP, conj[Sd]}, {conj[Sd], VP, Sd}} -> delta,
   {{Sd, VZ, conj[Sd]}, {conj[Sd], VZ, Sd}} -> delta,
   {{Sd, bar[Cha], bar[Fu]}, {conj[Sd], Cha, Fu}} -> delta,
   {{Sd, conj[Hpm], conj[Su]}, {conj[Sd], Hpm, Su}} -> delta,
   {{Sd, conj[Su], conj[VWm]}, {conj[Sd], Su, VWm}} -> delta
}];

Print["testing colour factors of gluon and gluino self-energies ..."];

TestColourFactors[selfEnergy, {1 -> VG, 2 -> VG}, {
   {{VG, Fd, bar[Fd]}, {VG, bar[Fd], Fd}} -> 2 delta,
   {{VG, Fu, bar[Fu]}, {VG, bar[Fu], Fu}} -> 2 delta,
   (* the sign comes with SARAH's index order of the ghost vertex *)
   {{VG, gG, bar[gG]}, {VG, bar[gG], gG}} -> -3 delta,
   {{VG, Glu, Glu}, {VG, Glu, Glu}} -> 3 delta,
   {{VG, Sd, conj[Sd]}, {VG, conj[Sd], Sd}} -> 2 delta,
   {{VG, Su, conj[Su]}, {VG, conj[Su], Su}} -> 2 delta,
   {{VG, VG, VG}, {VG, VG, VG}} -> 3 delta
}];

TestColourFactors[selfEnergy, {1 -> Glu, 2 -> Glu}, {
   {{Glu, Fd, conj[Sd]}, {Glu, bar[Fd], Sd}} -> 2 delta,
   {{Glu, Fu, conj[Su]}, {Glu, bar[Fu], Su}} -> 2 delta,
   {{Glu, Glu, VG}, {Glu, Glu, VG}} -> 3 delta,
   {{Glu, Sd, bar[Fd]}, {Glu, conj[Sd], Fd}} -> 2 delta,
   {{Glu, Su, bar[Fu]}, {Glu, conj[Su], Fu}} -> 2 delta
}];

Print["testing colour factors of quark-gluon vertex corrections ..."];

(* lambda^b lambda^a lambda^b = -2/3 lambda^a for an exchanged gluon or
   gluino; f^abc lambda^b lambda^c = +-3 I lambda^a, with the sign of
   SARAH's index order of fSU3 *)
TestColourFactors[triangle, {1 -> Fd, 2 -> bar[Fd], 3 -> VG}, {
   {{Fd, Ah, bar[Fd]}, {bar[Fd], Ah, Fd}, {VG, Fd, bar[Fd]}} -> lam,
   {{Fd, Chi, conj[Sd]}, {bar[Fd], Chi, Sd}, {VG, Sd, conj[Sd]}} -> lam,
   {{Fd, Glu, conj[Sd]}, {bar[Fd], Glu, Sd}, {VG, Sd, conj[Sd]}} -> -2/3 lam,
   {{Fd, hh, bar[Fd]}, {bar[Fd], hh, Fd}, {VG, Fd, bar[Fd]}} -> lam,
   {{Fd, VG, bar[Fd]}, {bar[Fd], VG, Fd}, {VG, Fd, bar[Fd]}} -> -2/3 lam,
   {{Fd, VP, bar[Fd]}, {bar[Fd], VP, Fd}, {VG, Fd, bar[Fd]}} -> lam,
   {{Fd, VZ, bar[Fd]}, {bar[Fd], VZ, Fd}, {VG, Fd, bar[Fd]}} -> lam,
   {{Fd, bar[Cha], conj[Su]}, {bar[Fd], Cha, Su}, {VG, Su, conj[Su]}} -> lam,
   {{Fd, bar[Fd], VG}, {bar[Fd], Fd, VG}, {VG, VG, VG}} -> -3 I lam,
   {{Fd, conj[Hpm], bar[Fu]}, {bar[Fd], Hpm, Fu}, {VG, Fu, bar[Fu]}} -> lam,
   {{Fd, conj[Sd], Glu}, {bar[Fd], Sd, Glu}, {VG, Glu, Glu}} -> -3 I lam,
   {{Fd, conj[VWm], bar[Fu]}, {bar[Fd], VWm, Fu}, {VG, Fu, bar[Fu]}} -> lam
}];

PrintTestSummary[];
