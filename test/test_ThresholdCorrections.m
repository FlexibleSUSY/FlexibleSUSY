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

Needs["TestSuite`", "TestSuite.m"];
Needs["ThresholdCorrections`", "ThresholdCorrections.m"];

Print["testing InvertRelation[] ..."];

TestEquality[ThresholdCorrections`Private`InvertRelation[A,B,A],
             {A,B}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[A,B + C,A],
             {A,B + C}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[Transpose[A],B,A],
             {A,SARAH`Tp[B]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`Tp[A],B,A],
             {A,SARAH`Tp[B]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[ConjugateTranspose[A],B,A],
             {A,SARAH`Adj[B]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`Adj[A],B,A],
             {A,SARAH`Adj[B]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[FlexibleSUSY`Diag[A],B,A],
             {A,FlexibleSUSY`Diag[B]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[A,V],C,A],
             {A,SARAH`MatMul[C,SARAH`Adj[V]]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[V,A],C,A],
             {A,SARAH`MatMul[SARAH`Adj[V],C]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[U,A,V],C,A],
             {A,SARAH`MatMul[SARAH`Adj[U],C,SARAH`Adj[V]]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[SARAH`Adj[U],A,V],C,A],
             {A,SARAH`MatMul[U,C,SARAH`Adj[V]]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[U,A,SARAH`Adj[V]],C,A],
             {A,SARAH`MatMul[SARAH`Adj[U],C,V]}
            ];

TestEquality[ThresholdCorrections`Private`InvertRelation[SARAH`MatMul[SARAH`Adj[U],A,SARAH`Adj[V]],C,A],
             {A,SARAH`MatMul[U,C,V]}
            ];


Print["testing ExtractSymbols[] ..."];

TestEquality[ThresholdCorrections`Private`ExtractSymbols[a], {a}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[a[i,j]], {a}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[a[i,j] + b], {b,a}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[a[i,j] b], {b,a}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[SARAH`sum[i,1,3,Y]], {Y}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[SARAH`sum[i,1,3,Y[i,j]]], {Y}];
TestEquality[ThresholdCorrections`Private`ExtractSymbols[SARAH`sum[i,1,3,Y[i,j] U[i,k]]], {U,Y}];


Print["testing ToMatrixExpression[] ..."];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{}],
             Null
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{Y[1,1]}}],
             Y
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{Y[1,1],Y[1,2]},{Y[2,1],Y[2,2]}}],
             Y
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{Y[1,1],Y[2,1]},{Y[1,2],Y[2,2]}}],
             SARAH`Tp[Y]
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{Y[1,1],0},{0,Y[2,2]}}],
             FlexibleSUSY`Diag[Y]
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{SARAH`sum[i,1,2,Y[1,i] U[i,1]],
                                          SARAH`sum[i,1,2,Y[1,i] U[i,2]]},
                                         {SARAH`sum[i,1,2,Y[2,i] U[i,1]],
                                          SARAH`sum[i,1,2,Y[2,i] U[i,2]]}}],
             SARAH`MatMul[Y,U]
            ];

TestEquality[ThresholdCorrections`Private`ToMatrixExpression[{{SARAH`sum[i,1,2,SARAH`sum[k,1,2,V[1,i] Y[i,k] U[k,1]]],
                                          SARAH`sum[i,1,2,SARAH`sum[k,1,2,V[1,i] Y[i,k] U[k,2]]]},
                                         {SARAH`sum[i,1,2,SARAH`sum[k,1,2,V[2,i] Y[i,k] U[k,1]]],
                                          SARAH`sum[i,1,2,SARAH`sum[k,1,2,V[2,i] Y[i,k] U[k,2]]]}}],
             SARAH`MatMul[V,Y,U]
            ];

Print["testing threshold corrections of massive vector bosons ..."];

(* BSM particles of a toy model: a charged vector boson VX (Q = 2) with its
   Goldstone boson GX, a coloured real vector octet VO, a Dirac fermion FX *)
Block[{TreeMasses`GetSusyParticles, TreeMasses`GetDimension,
       TreeMasses`GetDimensionStartSkippingSMGoldstones,
       TreeMasses`GetElectricCharge, TreeMasses`IsMajoranaFermion,
       TreeMasses`IsDiracFermion, TreeMasses`IsRealScalar,
       TreeMasses`IsComplexScalar, TreeMasses`IsRealVector,
       TreeMasses`IsVector, SARAH`getIndizesWI, SARAH`Gauge, SA`Dynkin,
       Global`FiniteLog, logs, em, strong},
      TreeMasses`GetDimension[_] := 1;
      TreeMasses`GetDimensionStartSkippingSMGoldstones[_] := 1;
      TreeMasses`GetElectricCharge[p_] := If[p === VO, 0, 2];
      TreeMasses`IsMajoranaFermion[_] := False;
      TreeMasses`IsDiracFermion[p_] := p === FX;
      TreeMasses`IsRealScalar[_] := False;
      TreeMasses`IsComplexScalar[p_] := p === GX;
      TreeMasses`IsRealVector[p_] := p === VO;
      TreeMasses`IsVector[p_] := MemberQ[{VX, VO}, p];
      SARAH`getIndizesWI[VX] = {{SARAH`lorentz, 4}};
      SARAH`getIndizesWI[VO] = {{SARAH`color, 8}, {SARAH`lorentz, 4}};
      SARAH`getIndizesWI[GX | FX] = {};
      SARAH`Gauge = {{G, SARAH`SU[3], SARAH`color, g3}};
      SA`Dynkin[VO, 1] = 3;
      SA`Dynkin[__] := 0;
      Global`FiniteLog[Abs[m_/Global`currentScale]] := L[m];
      logs[particles_List, coupling_, scheme_] := (
          TreeMasses`GetSusyParticles[] = particles;
          Expand[ThresholdCorrections`Private`CalculateCoupling[coupling, scheme]]);
      em = {SARAH`electricCharge, SARAH`electricCharge, SARAH`U[1]};
      strong = {g3, SARAH`color, SARAH`SU[3]};
      (* opposite sign for a vector boson and a fermion *)
      TestEquality[logs[{FX}, em, FlexibleSUSY`DRbar], -4 4/3 L[FlexibleSUSY`M[FX]]];
      TestEquality[logs[{VX}, em, FlexibleSUSY`DRbar], 4 22/3 L[FlexibleSUSY`M[VX]]];
      (* -7 Q^2 with the Goldstone boson, as for the W boson *)
      TestEquality[logs[{VX, GX}, em, FlexibleSUSY`DRbar] /. L[_] :> l, 4 7 l];
      (* MS-bar scheme: constant -1/3 Q^2 *)
      TestEquality[logs[{VX}, em, FlexibleSUSY`MSbar],
                   Expand[4 (22/3 L[FlexibleSUSY`M[VX]] - 1/3)]];
      (* real vector boson in the adjoint representation of SU(3) (C_A = 3):
         11/3 C_A as in the beta function.  The schemes differ by C_A/6 for
         the massive vector and by C_A/6 for the gluon. *)
      TestEquality[logs[{VO}, strong, FlexibleSUSY`DRbar],
                   11 L[FlexibleSUSY`M[VO]] + 1/2];
      TestEquality[logs[{VO}, strong, FlexibleSUSY`MSbar],
                   11 L[FlexibleSUSY`M[VO]] - 1/2];
     ];


PrintTestSummary[];
