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

Off[General::spell]

Model`Name = "SMNoFV";
Model`NameLaTeX ="Standard Model without flavour mixing";
Model`Authors = "F.Staub, FlexibleSUSY";
Model`Date = "2026-12-25";

(*-------------------------------------------*)
(*   Particle Content*)
(*-------------------------------------------*)

(* Gauge Groups *)

Gauge[[1]]={B,   U[1], hypercharge, g1,False};
Gauge[[2]]={WB, SU[2], left,        g2,True};
Gauge[[3]]={G,  SU[3], color,       g3,False};


(* Matter Fields *)

FermionFields[[1]] = {q, 3, {uL0, dL0},     1/6, 2,  3};
FermionFields[[2]] = {l, 3, {vL0, eL0},    -1/2, 2,  1};
FermionFields[[3]] = {d, 3, conj[dR0],     1/3, 1, -3};
FermionFields[[4]] = {u, 3, conj[uR0],    -2/3, 1, -3};
FermionFields[[5]] = {e, 3, conj[eR0],       1, 1,  1};

ScalarFields[[1]] =  {H, 1, {Hp, H0},     1/2, 2,  1};


(*----------------------------------------------*)
(*   DEFINITION                                 *)
(*----------------------------------------------*)

NameOfStates={GaugeES, EWSB};

(* ----- Before EWSB ----- *)

DEFINITION[GaugeES][LagrangianInput]= {
    {LagHC, {AddHC->True}},
    {LagNoHC,{AddHC->False}}
};


LagNoHC = -mu2 conj[H].H - 1/2 \[Lambda] conj[H].H.conj[H].H;
LagHC =  -(Yd conj[H].d.q + Ye conj[H].e.l + Yu u.q.H);


(* Gauge Sector *)

DEFINITION[EWSB][GaugeSector] =
{
  {{VB,VWB[3]},{VP,VZ},ZZ},
  {{VWB[1],VWB[2]},{VWp,conj[VWp]},ZW}
};


(* ----- VEVs ---- *)

DEFINITION[EWSB][VEVs]=
{    {H0, {v, 1/Sqrt[2]}, {Ah, \[ImaginaryI]/Sqrt[2]},{hh, 1/Sqrt[2]}}     };


(* ----- Flavors ---- *)

DEFINITION[EWSB][Flavors] = {
    {dL0, {dL, sL, bL}},
    {dR0, {dR, sR, bR}},
    {uL0, {uL, cL, tL}},
    {uR0, {uR, cR, tR}},
    {eL0, {eL, mL, tauL}},
    {eR0, {eR, mR, tauR}},
    {vL0, {veL, vmL, vtL}}
};


(*------------------------------------------------------*)
(* Dirac-Spinors *)
(*------------------------------------------------------*)

DEFINITION[EWSB][DiracSpinors] = {
    Fd -> {dL, dR},
    Fs -> {sL, sR},
    Fb -> {bL, bR},
    Fu -> {uL, uR},
    Fc -> {cL, cR},
    Ft -> {tL, tR},
    Fe -> {eL, eR},
    Fm -> {mL, mR},
    Ftau -> {tauL, tauR},
    Fve -> {veL, 0},
    Fvm -> {vmL, 0},
    Fvt -> {vtL, 0}
};

DEFINITION[GaugeES][DiracSpinors] = {
    Fd1 -> {dL0, 0},
    Fd2 -> {0, dR0},
    Fu1 -> {uL0, 0},
    Fu2 -> {0, uR0},
    Fe1 -> {eL0, 0},
    Fe2 -> {0, eR0},
    Fv -> {vL0, 0}
};
