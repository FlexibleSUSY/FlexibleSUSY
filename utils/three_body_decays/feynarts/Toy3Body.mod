(*
   Toy3Body.mod: FeynArts classes model to cross-check the generic
   F -> F F F squared amplitudes of ffff.py with FeynArts/FormCalc.

   Fields:
     F[1]  X0   Majorana, mass MX0 (decays)
     F[2]  X1   Majorana, mass MX1
     F[3]  f    Dirac, mass MF
     S[1]  S    real scalar, mass MS
     S[2]  St   complex scalar with the charge of f, mass MSt
     V[1]  Z    real massive vector, mass MZ (gauge parameter GaugeXi[V[1]];
                unitary gauge: GaugeXi -> Infinity in the result)

   Lagrangian (hermitian, Majorana fields X0, X1):
     S  X1bar (c PL + c^* PR) X0  +  S fbar (y PL + y^* PR) f
     Z_mu X1bar gamma^mu (g PL - g^* PR) X0  +  Z_mu fbar gamma^mu (gL PL + gR PR) f   (gL, gR real)
     St^* fbar (a PL + b PR) X0 + St^* fbar (a1 PL + b1 PR) X1 + h.c.
   FeynArts couplings are i times these.
*)

IndexRange[ Index[Generation] ] = {1}

ViolatesQ[ q__ ] := Plus[q] =!= 0

M$ClassesDescription = {
  F[1] == {
	SelfConjugate -> True,
	Mass -> MX0,
	PropagatorLabel -> "X0",
	PropagatorType -> Straight,
	PropagatorArrow -> None },
  F[2] == {
	SelfConjugate -> True,
	Mass -> MX1,
	PropagatorLabel -> "X1",
	PropagatorType -> Straight,
	PropagatorArrow -> None },
  F[3] == {
	SelfConjugate -> False,
	Mass -> MF,
	QuantumNumbers -> -Charge,
	PropagatorLabel -> "f",
	PropagatorType -> Straight,
	PropagatorArrow -> Forward },
  S[1] == {
	SelfConjugate -> True,
	Mass -> MS,
	PropagatorLabel -> "S",
	PropagatorType -> ScalarDash,
	PropagatorArrow -> None },
  S[2] == {
	SelfConjugate -> False,
	Mass -> MSt,
	QuantumNumbers -> -Charge,
	PropagatorLabel -> "St",
	PropagatorType -> ScalarDash,
	PropagatorArrow -> Forward },
  V[1] == {
	SelfConjugate -> True,
	Mass -> MZ,
	PropagatorLabel -> "Z",
	PropagatorType -> Sine,
	PropagatorArrow -> None }
}


M$CouplingMatrices = {
  (* F-F-S:  G . { omega[-], omega[+] } *)
  C[ F[2], F[1], S[1] ] == I { {c}, {Conjugate[c]} },
  C[ -F[3], F[3], S[1] ] == I { {y}, {Conjugate[y]} },

  C[ -F[3], F[1], -S[2] ] == I { {a}, {b} },
  C[ F[1], F[3], S[2] ] == I { {Conjugate[b]}, {Conjugate[a]} },
  C[ -F[3], F[2], -S[2] ] == I { {a1}, {b1} },
  C[ F[2], F[3], S[2] ] == I { {Conjugate[b1]}, {Conjugate[a1]} },

  (* F-F-V:  G . { gamma[mu] omega[-], gamma[mu] omega[+] } *)
  C[ F[2], F[1], V[1] ] == I { {g}, {-Conjugate[g]} },
  C[ -F[3], F[3], V[1] ] == I { {gL}, {gR} }
}

M$LastModelRules = {}
