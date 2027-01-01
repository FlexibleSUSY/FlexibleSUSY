(* Checks the order of the fermions in SARAH vertices (MSSM), see README.rst.
   usage: MathKernel -noprompt -run 'outDir = "<scratch dir>"; Get["sarah_fermion_order.m"]; Quit[]' *)

Needs["SARAH`"];
SARAH`SARAH[OutputDirectory] = outDir;
Start["MSSM"];

(* random numerical values for every parameter, conj -> complex conjugate *)
SeedRandom[1];
store = <||>;
num[expr_] := Module[{atoms, e},
   e = expr /. Susyno`LieGroups`conj[x_] :> Conjugate[x];
   atoms = Union[Cases[e, (s_Symbol[__Integer] /; Context[s] =!= "System`") |
                        (s_Symbol /; Context[s] =!= "System`"), {0, Infinity}]];
   atoms = Select[atoms, !KeyExistsQ[store, #] &];
   (* gauge couplings, angles and VEVs are real; mixing matrices and the rest complex *)
   Scan[(store[#] = If[MemberQ[{g1, g2, g3, ThetaW, vd, vu, v, TanBeta}, #] || MatchQ[#, (ZP|ZH|ZA)[__]],
                       RandomReal[{0.1, 1}], RandomComplex[{-1 - I, 1 + I}]]) &, atoms];
   N[e /. Normal[store]]];

cL[v_] := num[v[[2, 1]]];
cR[v_] := num[v[[3, 1]]];
pr[name_, x_] := Print["RESULT ", name, ": ", Chop[x, 10^-12]];

vZ12 = Vertex[{Chi[{1}], Chi[{2}], VZ}];
vZ21 = Vertex[{Chi[{2}], Chi[{1}], VZ}];
Print["RESULT Chi Chi VZ (1,2): ", InputForm[vZ12]];
pr["ChiChiVZ L(1,2) + R(2,1)", cL[vZ12] + cR[vZ21]];
pr["ChiChiVZ R(1,2) + L(2,1)", cR[vZ12] + cL[vZ21]];
pr["ChiChiVZ L(1,2) - L(2,1)", cL[vZ12] - cL[vZ21]];

vh12 = Vertex[{Chi[{1}], Chi[{2}], hh[{1}]}];
vh21 = Vertex[{Chi[{2}], Chi[{1}], hh[{1}]}];
pr["ChiChihh L(1,2) - L(2,1)", cL[vh12] - cL[vh21]];
pr["ChiChihh R(1,2) - R(2,1)", cR[vh12] - cR[vh21]];

va = Vertex[{Chi[{1}], Cha[{2}], conj[VWm]}];
vb = Vertex[{Cha[{2}], Chi[{1}], conj[VWm]}];
vc = Vertex[{bar[Cha[{2}]], Chi[{1}], VWm}];
Print["RESULT Chi Cha conj[VWm]: ", InputForm[va]];
Print["RESULT Cha Chi conj[VWm]: ", InputForm[vb]];
Print["RESULT bar[Cha] Chi VWm: ", InputForm[vc]];
(* if the first fermion is the barred one:
   (chibar G Cha W+)^dagger = Chabar Gbar chi W- with Gbar = gamma (L^* PL + R^* PR);
   SARAH's coefficients include the factor i of the Feynman rule: c -> -conj(c) *)
pr["L(bar[Cha] Chi VWm) + conj L(Chi Cha conj[VWm])", cL[vc] + Conjugate[cL[va]]];
pr["R(bar[Cha] Chi VWm) + conj R(Chi Cha conj[VWm])", cR[vc] + Conjugate[cR[va]]];
pr["L(bar[Cha] Chi VWm) + conj R(Chi Cha conj[VWm])", cL[vc] + Conjugate[cR[va]]];
pr["L(Cha Chi conj[VWm]) - L(Chi Cha conj[VWm])", cL[vb] - cL[va]];
pr["L(Cha Chi conj[VWm]) + R(Chi Cha conj[VWm])", cL[vb] + cR[va]];

(* scalar: (chibar (L PL + R PR) Cha conj[Hpm])^dagger = Chabar (R^* PL + L^* PR) chi Hpm *)
sa = Vertex[{Chi[{1}], Cha[{2}], conj[Hpm[{2}]]}];
sc = Vertex[{bar[Cha[{2}]], Chi[{1}], Hpm[{2}]}];
pr["L(bar[Cha] Chi Hpm) + conj R(Chi Cha conj[Hpm])", cL[sc] + Conjugate[cR[sa]]];
pr["L(bar[Cha] Chi Hpm) + conj L(Chi Cha conj[Hpm])", cL[sc] + Conjugate[cL[sa]]];
