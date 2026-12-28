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
Needs["BetaFunction`", "BetaFunction.m"];

Print["testing ProtectTensorProducts[] ..."];

TestEquality[CConversion`ProtectTensorProducts[a,i,j],
             a];

TestEquality[CConversion`ProtectTensorProducts[f[i],i,j],
             f[i]];

TestEquality[CConversion`ProtectTensorProducts[f[i] f[1],i,j],
             f[i] f[1]];

TestEquality[CConversion`ProtectTensorProducts[f[i] f[j],i,j],
             CConversion`TensorProd[f,f][i,j]];

TestEquality[CConversion`ProtectTensorProducts[f[i] f[j],j,i],
             CConversion`TensorProd[f,f][j,i]];

TestEquality[CConversion`ProtectTensorProducts[f[i] F[a+b][j],i,j],
             CConversion`TensorProd[f,F[a+b]][i,j]];

TestEquality[CConversion`ProtectTensorProducts[f[y][i] F[a+b][j],i,j],
             CConversion`TensorProd[f[y],F[a+b]][i,j]];

TestEquality[CConversion`ProtectTensorProducts[(f+g)[i] F[a+b][j],i,j],
             CConversion`TensorProd[f+g,F[a+b]][i,j]];

TestEquality[CConversion`ProtectTensorProducts[x[i](f[j]+g[j]),i,j],
             CConversion`TensorProd[x,f+g][i,j]];

TestEquality[CConversion`ProtectTensorProducts[(x[i]+y[i])f[j],i,j],
             CConversion`TensorProd[x+y,f][i,j]];

TestEquality[CConversion`ProtectTensorProducts[conj[x[i]] f[j],i,j],
             CConversion`TensorProd[conj[x],f][i,j]];

TestEquality[CConversion`ProtectTensorProducts[x[i] conj[f[j]],i,j],
             CConversion`TensorProd[x,conj[f]][i,j]];

Print["testing CreateParameterBlocks[] ..."];

Module[{real, complex, betas},
       real    = CConversion`realScalarCType;
       complex = CConversion`complexScalarCType;
       betas = {
           BetaFunction`BetaFunction[g1, CConversion`ScalarType[real], {}],
           BetaFunction`BetaFunction[mu, CConversion`ScalarType[complex], {}],
           BetaFunction`BetaFunction[Yu, CConversion`MatrixType[real, 3, 3], {}],
           BetaFunction`BetaFunction[mq2, CConversion`MatrixType[complex, 3, 3], {}]
       };
       TestEquality[BetaFunction`CreateParameterBlocks[betas], "1, 2, 9, 18"];
       TestEquality[BetaFunction`CreateParameterBlocks[{}], ""];
       (* the blocks must cover all parameters *)
       TestEquality[Total[ToExpression["{" <> BetaFunction`CreateParameterBlocks[betas] <> "}"]],
                    BetaFunction`CountNumberOfParameters[betas]];
];

PrintTestSummary[];
