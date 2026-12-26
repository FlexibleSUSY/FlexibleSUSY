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

(* Implementation of the THDM 2-loop threshold corrections O(h_t^4 g3^2)
   from arxiv:1508.00576 and arxiv:1407.4081 *)

BeginPackage["THDMThresholds2LAtAs`"];

GetTHDMThresholds2LAtAs::usage = "GetTHDMThresholds2LAtAs[yt, g3, At,
 mu, MS, tanb] returns the list of the 2-loop threshold corrections
 O(yt^4 g3^2) for lambda_1 ... lambda_7 at the scale MS, using the
 convention of arxiv:hep-ph/9307201 and arxiv:1508.00576.  The stop
 masses are assumed to be equal to MS, and the gluino mass, too, unless
 lightGluino -> True is set.

 yt is the top Yukawa coupling of the THDM.  The 2-loop corrections of
 arxiv:1508.00576, Eqs. (59)-(63), belong to 1-loop corrections written
 in terms of the top Yukawa coupling of the MSSM, Eqs. (25), (28) and (29),

    h_t = yt / (1 - 4/3 g3^2/(4 Pi)^2 Xt/MS),   Xt = At - mu/tanb.

 By default the 2-loop terms from inserting this h_t into the 1-loop
 corrections O(h_t^4) are included.

 Option:

    lightGluino -> True

 returns the corrections for a gluino that is part of the THDM, up to
 terms suppressed by M3/MS.  At is then given in the DR-bar scheme.";

lightGluino::usage = "Option of GetTHDMThresholds2LAtAs.";

Begin["`Private`"];

(* arxiv:1508.00576, Eqs. (45)-(52), terms O(h_t^4) without the
   prefactor h_t^4/(4 Pi)^2; a = At/MS, m = mu/MS *)
lambda1LAtAt[a_, m_] := {
    -m^4/2,
    6 a^2 (1 - a^2/12),
    m^2 (3 - a^2)/2,
    m^2 (3 - a^2)/2,
    -m^2 a^2/2,
    m^3 a/2,
    m a (a^2 - 6)/2
};

(* arxiv:1508.00576, Eqs. (59)-(63), without the prefactor
   h_t^4 g3^2/(4 Pi)^4.

   Note: Eq. (61) is too small by a factor 2.  Expanding Eq. (58) in
   mu/tanb gives 8 a m^2 (1 - a/2) for lambda_3 + lambda_4 + lambda_5,
   because this sum enters lambda of the light Higgs with the factor
   2 sinb^2 cosb^2. *)
lambda2LAtAs[a_, m_] := {
    -4/3 m^4,
    16 (-2 a + a^3/3 - a^4/12),
    4 a m^2 (1 - a/2),
    4 a m^2 (1 - a/2),
    0,
    4/3 m^3 (-1 + a),
    4 m (2 - a^2 + a^3/3)
};

(* As lambda2LAtAs, but for a light gluino, M3 << MS.

   For M3 = 0 the 2-loop effective potential depends on A_t and mu only
   through the doublet w = At H2 - mu H1 (stop mixing), in even powers.
   It is symmetric under the exchange of left- and right-handed
   (s)quarks, so its terms O(h_t^4 g3^2) are

      1/2 [ c0 |H2|^4 + c1/2 (|H2|^2 |w|^2 + |H2^+ w|^2) + c2 |w|^4 ].

   The coefficients c_i follow from the correction for one light Higgs
   doublet, arxiv:1407.4081, Eq. (35),

      c0 + c1 x^2 + c2 x^4 = -8 (3 - 2 x^2 + x^4/6),   x = Xt/MS. *)
lambda2LAtAsLightGluino[a_, m_] := {
    -4/3 m^4,
    -24 + 16 a^2 - 4/3 a^4,
    4/3 m^2 (3 - a^2),
    4/3 m^2 (3 - a^2),
    -4/3 m^2 a^2,
    4/3 m^3 a,
    4/3 m a (a^2 - 6)
};

Options[GetTHDMThresholds2LAtAs] = { lightGluino -> False };

GetTHDMThresholds2LAtAs[yt_, g3_, At_, mu_, MS_, tanb_, OptionsPattern[]] :=
    Module[{a = At/MS, m = mu/MS, ytShift},
        (* (h_t^4 - yt^4)/yt^4 at O(g3^2/(4 Pi)^2) *)
        ytShift = 16/3 (a - m/tanb);
        yt^4 g3^2/(4 Pi)^4 If[OptionValue[lightGluino],
            lambda2LAtAsLightGluino[a, m],
            lambda2LAtAs[a, m] + ytShift lambda1LAtAt[a, m]
        ]
    ];

End[];

EndPackage[];
