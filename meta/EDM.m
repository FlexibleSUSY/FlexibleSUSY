(* ::Package:: *)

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

BeginPackage["EDM`"];

EDMForwardDeclaration::usage = "Create forward declarations for EDM functions";
NeutronEDMQuarks::usage = "Returns the up, down and strange quarks, e.g. {Fu[1], Fd[1], Fd[2]}";
NeutronEDMFormFactorRequests::usage = "Returns the FFV form factors (photon and gluon) needed for the neutron EDM";
NeutronEDMVertices::usage = "Returns the vertices that the neutron EDM uses directly";
CreateNeutronEDMCalculation::usage = "Creates the body of the C++ function calculate_neutron_edm";

Begin["`Private`"];

EDMForwardDeclaration[field_Symbol, functionName_String] :=
"template double " <> FlexibleSUSY`FSModelName <> "_edm::" <> functionName <> "<" <>
   CXXDiagrams`CXXNameOfField[field, prefixNamespace -> FlexibleSUSY`FSModelName <> "_cxx_diagrams::fields"] <>
   ">(" <>
   "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&, const softsusy::QedQcd&" <> If[TreeMasses`GetDimension[field] =!= 1, ", int", ""] <> ");"

NeutronEDMQuarks[] :=
   Module[{quarks = {TreeMasses`GetSMUpQuark[], TreeMasses`GetSMDownQuark[], TreeMasses`GetSMStrangeQuark[]}},
      Utils`AssertOrQuit[FreeQ[quarks, Null],
         NeutronEDMQuarks::noquarks, ToString[quarks]];
      quarks
   ];
NeutronEDMQuarks::noquarks = "Error: the neutron EDM needs the up, down and strange quarks, found `1`.";

QuarkField[q_[_]] := q;
QuarkField[q_] := q;

(* index of the quark in its multiplet (C++ convention), or None *)
QuarkIndex[q_[idx_Integer]] := idx - 1;
QuarkIndex[q_] := None;

NeutronEDMFormFactorRequests[] :=
   DeleteDuplicates @ Flatten[
      {# -> {#, TreeMasses`GetPhoton[]}, # -> {#, TreeMasses`GetGluon[]}}& /@
         DeleteDuplicates[QuarkField /@ NeutronEDMQuarks[]]
   ];

NeutronEDMVertices[] :=
   Module[{d = QuarkField[TreeMasses`GetSMDownQuark[]]},
      {{SARAH`bar[d], d, TreeMasses`GetGluon[]}}
   ];

(* C++ expression for the dipole moment of quark q with the vector v,
   without dividing by the coupling *)
CreateQuarkDipole[q_, v_] :=
   Module[{field = CXXDiagrams`CXXNameOfField[QuarkField[q]],
           idx = QuarkIndex[q], idxArgs, massIdx},
      idxArgs = If[idx === None, "", ToString[idx] <> ", " <> ToString[idx] <> ", "];
      massIdx = If[idx === None, "{}", "{" <> ToString[idx] <> "}"];
      "dipole(" <> FlexibleSUSY`FSModelName <> "_FFV_form_factors::calculate_form_factors<" <>
         field <> ", " <> field <> ", " <> CXXDiagrams`CXXNameOfField[v] <> ">(" <>
         idxArgs <> "model, true), context.mass<" <> field <> ">(" <> massIdx <> "))"
   ];

CreateNeutronEDMCalculation[False] := "static_cast<void>(model);\nstatic_cast<void>(qedqcd);\n\nreturn 0.;";

CreateNeutronEDMCalculation[True] :=
   Module[{u, d, s, photon = TreeMasses`GetPhoton[], gluon = TreeMasses`GetGluon[],
           gsVertex = First[NeutronEDMVertices[]]},
      {u, d, s} = NeutronEDMQuarks[];
"context_base context{model};

// Only BSM diagrams are included (discard_SM_contributions = true): the
// diagrams with only SM fields in the loop have real couplings and don't
// contribute to the EDMs, and those with massless gluons give NaN.

// dipole moment from the FFV form factors, as in calculate_edm()
const auto dipole = [](const std::valarray<std::complex<double>>& form_factors, double mass) {
   return 0.5*(form_factors[3] - form_factors[2]).imag()*mass;
};

// The photon couples to a fermion with charge Q as -Q e (e = unit_charge),
// the gluon to a quark as -g_s T^a (the vertex holds the coefficient of
// lambda^a = 2 T^a), i.e. D = d + i e Q A + i g_s T^a G^a: the same sign
// convention for both, as assumed in neutron_edm::Quark_dipoles.
const double e = unit_charge(context);
using GluonVertex = Vertex<" <> StringRiffle[CXXDiagrams`CXXNameOfField /@ gsVertex, ", "] <> ">;
const double gs = -2*GluonVertex::evaluate(GluonVertex::indices_type{}, context).left().real();

neutron_edm::Quark_dipoles dipoles;
dipoles.d_u = " <> CreateQuarkDipole[u, photon] <> "/e;
dipoles.d_d = " <> CreateQuarkDipole[d, photon] <> "/e;
dipoles.d_s = " <> CreateQuarkDipole[s, photon] <> "/e;
dipoles.cd_u = " <> CreateQuarkDipole[u, gluon] <> "/gs;
dipoles.cd_d = " <> CreateQuarkDipole[d, gluon] <> "/gs;
dipoles.cd_s = " <> CreateQuarkDipole[s, gluon] <> "/gs;

// neutron EDM / e in 1/GeV, converted to cm
return neutron_edm::calculate_neutron_edm(dipoles, model.get_scale(), qedqcd)*neutron_edm::hbarc_GeV_cm;"
   ];

Utils`MakeUnknownInputDefinition[CreateNeutronEDMCalculation];

End[];
EndPackage[];
