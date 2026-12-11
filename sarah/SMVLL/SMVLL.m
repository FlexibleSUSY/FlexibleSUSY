Off[General::spell]

Model`Name = "SMVLL";
Model`NameLaTeX ="SM with vector-like lepton doublet and singlet";
Model`Authors = "Wojciech Kotlarski";
Model`Date = "2026-12-11";

(* Standard Model extended by one vector-like lepton doublet
   L4 = (1,2,-1/2), L4b = (1,2,+1/2) and one vector-like charged
   lepton singlet E4b = (1,1,-1), E4 = (1,1,+1) (left-handed Weyl
   fields).  The vector-like leptons mix with the SM leptons through
   Yukawa couplings to the Higgs doublet, which violates lepton flavour.

   The gauge-invariant mass mixings l.L4b and e.E4b are removed by a
   rotation of (l, L4) and (e, E4) and are therefore not included. *)

(*-------------------------------------------*)
(*   Particle Content*)
(*-------------------------------------------*)

(* Gauge Groups *)

Gauge[[1]]={B,   U[1], hypercharge, g1,False};
Gauge[[2]]={WB, SU[2], left,        g2,True};
Gauge[[3]]={G,  SU[3], color,       g3,False};

(* Matter Fields *)

FermionFields[[1]] = {q,   3, {uL, dL},             1/6,  2,  3};
FermionFields[[2]] = {l,   3, {vL, eL},            -1/2,  2,  1};
FermionFields[[3]] = {d,   3, conj[dR],             1/3,  1, -3};
FermionFields[[4]] = {u,   3, conj[uR],            -2/3,  1, -3};
FermionFields[[5]] = {e,   3, conj[eR],               1,  1,  1};

(* vector-like leptons *)
FermionFields[[6]] = {L4,  1, {vL4, eL4},          -1/2,  2,  1};
FermionFields[[7]] = {L4b, 1, {conj[vR4], conj[eR4]}, 1/2, -2,  1};
FermionFields[[8]] = {E4,  1, conj[eR5],              1,  1,  1};
FermionFields[[9]] = {E4b, 1, eL5,                   -1,  1,  1};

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

LagHC = -(Yd conj[H].d.q + Ye conj[H].e.l + Yu u.q.H
          + YVL conj[H].E4.l       (* SM doublets - VL singlet  *)
          + YVE conj[H].e.L4       (* VL doublet - SM singlets  *)
          + lamVL conj[H].E4.L4    (* VL doublet - VL singlet   *)
          + lamVLb H.E4b.L4b       (* opposite chiralities      *)
          + MVL L4.L4b + MVE E4.E4b);

(* Gauge Sector *)

DEFINITION[EWSB][GaugeSector] =
{
  {{VB,VWB[3]},{VP,VZ},ZZ},
  {{VWB[1],VWB[2]},{VWp,conj[VWp]},ZW}
};

(* ----- VEVs ---- *)

DEFINITION[EWSB][VEVs]=
{    {H0, {v, 1/Sqrt[2]}, {Ah, \[ImaginaryI]/Sqrt[2]},{hh, 1/Sqrt[2]}}     };

DEFINITION[EWSB][MatterSector]=
    {{{{dL}, {conj[dR]}}, {{DL,Vd}, {DR,Ud}}},
     {{{uL}, {conj[uR]}}, {{UL,Vu}, {UR,Uu}}},
     {{{eL, eL4, eL5}, {conj[eR], conj[eR4], conj[eR5]}}, {{EL,Ve}, {ER,Ue}}}};

(*------------------------------------------------------*)
(* Dirac-Spinors *)
(*------------------------------------------------------*)

DEFINITION[EWSB][DiracSpinors]={
 Fd ->{  DL, conj[DR]},
 Fe ->{  EL, conj[ER]},
 Fu ->{  UL, conj[UR]},
 Fv ->{  vL, 0},
 FN ->{  vL4, vR4}};

DEFINITION[EWSB][GaugeES]={
 Fd1 ->{  FdL, 0},
 Fd2 ->{  0, FdR},
 Fu1 ->{  Fu1, 0},
 Fu2 ->{  0, Fu2},
 Fe1 ->{  Fe1, 0},
 Fe2 ->{  0, Fe2}};
