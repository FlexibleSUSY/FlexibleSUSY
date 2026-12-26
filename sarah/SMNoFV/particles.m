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

ParticleDefinitions[GaugeES] = {
      {H0,  {    PDG -> {0},
                 Width -> 0,
                 Mass -> Automatic,
                 FeynArtsNr -> 1,
                 LaTeX -> "H^0",
                 OutputName -> "H0" }},

      {Hp,  {    PDG -> {0},
                 Width -> 0,
                 Mass -> Automatic,
                 FeynArtsNr -> 2,
                 LaTeX -> "H^+",
                 OutputName -> "Hp" }},

      {VB,   { Description -> "B-Boson"}},
      {VG,   { Description -> "Gluon"}},
      {VWB,  { Description -> "W-Bosons"}},
      {gB,   { Description -> "B-Boson Ghost"}},
      {gG,   { Description -> "Gluon Ghost" }},
      {gWB,  { Description -> "W-Boson Ghost"}}

      };

  ParticleDefinitions[EWSB] = {

    {hh   ,  {  Description -> "Higgs",
                 PDG -> {25},
                 PDG.IX -> {101000001} }},

     {Ah   ,  {  Description -> "Pseudo-Scalar Higgs",
                 PDG -> {0},
                 PDG.IX ->{0},
                 Mass -> {0},
                 Width -> {0} }},

     {Hp,     { Description -> "Charged Higgs",
                 PDG -> {0},
                 PDG.IX ->{0},
                 Width -> {0},
                 Mass -> {0},
                 LaTeX -> {"H^+","H^-"},
                 OutputName -> {"Hp","Hm"},
                 ElectricCharge->1
                 }},

      {VP,   { Description -> "Photon"}},
      {VZ,   { Description -> "Z-Boson",
                   Goldstone -> Ah }},
      {VG,   { Description -> "Gluon" }},
      {VWp,  { Description -> "W+ - Boson",
                  Goldstone -> Hp }},
      {gP,   { Description -> "Photon Ghost"}},
      {gWp,  { Description -> "Positive W+ - Boson Ghost"}},
      {gWpC, { Description -> "Negative W+ - Boson Ghost" }},
      {gZ,   { Description -> "Z-Boson Ghost" }},
      {gG,   { Description -> "Gluon Ghost" }},

      {Fd,    { Description->"Down Quark",
              PDG -> {1},
              Mass -> 0.0035,
              FeynArtsNr -> 41,
              ElectricCharge -> -1/3,
              LaTeX -> "d",
              OutputName -> "d" }},

    {Fs,    { Description->"Strange Quark",
              PDG -> {3},
              Mass -> 0.104,
              FeynArtsNr -> 42,
              ElectricCharge -> -1/3,
              LaTeX -> "s",
              OutputName -> "s" }},

    {Fb,    { Description->"Bottom Quark",
              PDG -> {5},
              Mass -> 4.20,
              FeynArtsNr -> 43,
              ElectricCharge -> -1/3,
              LaTeX -> "b",
              OutputName -> "b" }},

    {Fu,    { Description->"Up Quark",
              PDG -> {2},
              Width -> 0,
              Mass -> 0.0015,
              ElectricCharge -> 2/3,
              FeynArtsNr -> 31,
              LaTeX -> "u",
              OutputName -> "u" }},

    {Fc,    { Description->"Charmed Quark",
              PDG -> {4},
              Width ->  0,
              Mass -> 1.27,
              ElectricCharge -> 2/3,
              FeynArtsNr -> 32,
              LaTeX -> "c",
              OutputName -> "c" }},

    {Ft,    { Description->"Top Quark",
              PDG -> {6},
              Width -> 1.59,
              Mass -> 171.2,
              ElectricCharge -> 2/3,
              FeynArtsNr -> 33,
              LaTeX -> "t",
              OutputName -> "t" }},

    {Fe,    { Description->"Electron",
              PDG -> {11},
              Mass -> 0.000511,
              FeynArtsNr -> 21,
              ElectricCharge -> -1,
              LaTeX -> "e",
              OutputName -> "e" }},

    {Fm,    { Description->"Muon",
              PDG -> {13},
              Mass -> 0.105,
              FeynArtsNr -> 22,
              ElectricCharge -> -1,
              LaTeX -> "m",
              OutputName -> "m" }},

    {Ftau,    { Description->"Tau",
                PDG -> {15},
                Mass -> 1.776,
                FeynArtsNr -> 23,
                ElectricCharge -> -1,
                LaTeX -> "\\tau",
                OutputName -> "ta" }},

    {Fve,    { Description->"Electron Neutrino",
               PDG -> {12},
               Width -> 0,
               Mass -> 0.,
               FeynArtsNr -> 51,
               ElectricCharge -> 0,
               LaTeX -> "\\nu_e",
               OutputName -> "ve" }},

    {Fvm,    { Description->"Muon Neutrino",
               PDG -> {14},
               Width -> 0,
               Mass -> 0.,
               FeynArtsNr -> 52,
               ElectricCharge -> 0,
               LaTeX -> "\\nu_{\\mu}",
               OutputName -> "vm" }},

    {Fvt,    { Description->"Tau Neutrino",
               PDG -> {16},
               Width -> 0,
               Mass -> 0.,
               FeynArtsNr -> 53,
               ElectricCharge -> 0,
               LaTeX -> "\\nu_{\\tau}",
               OutputName -> "vt" }}
};

 WeylFermionAndIndermediate = {

    {H,      {   PDG -> {0},
                 Width -> 0,
                 Mass -> Automatic,
                 LaTeX -> "H",
                 OutputName -> "" }},

   {dL, {LaTeX -> "d_L"}},
   {sL, {LaTeX -> "s_L"}},
   {bL, {LaTeX -> "b_L"}},
   {uL, {LaTeX -> "u_L"}},
   {cL, {LaTeX -> "c_L"}},
   {tL, {LaTeX -> "t_L"}},
   {eL, {LaTeX -> "e_L"}},
   {mL, {LaTeX -> "\\mu_L"}},
   {tauL, {LaTeX -> "\\tau_L"}},
   {dR, {LaTeX -> "d_R"}},
   {sR, {LaTeX -> "s_R"}},
   {bR, {LaTeX -> "b_R"}},
   {uR, {LaTeX -> "u_R"}},
   {cR, {LaTeX -> "c_R"}},
   {tR, {LaTeX -> "t_R"}},
   {eR, {LaTeX -> "e_R"}},
   {mR, {LaTeX -> "\\mu_R"}},
   {tauR, {LaTeX -> "\\tau_R"}},
   {dL0, {LaTeX -> "d_L^0"}},
   {uL0, {LaTeX -> "u_L^0"}},
   {eL0, {LaTeX -> "e_L^0"}},
   {dR0, {LaTeX -> "d_R^0"}},
   {uR0, {LaTeX -> "u_R^0"}},
   {eR0, {LaTeX -> "e_R^0"}},
   {vL0, {LaTeX -> "\\nu_L^0"}},
   {veL, {LaTeX -> "\\nu_e"}},
   {vmL, {LaTeX -> "\\nu_\\mu"}},
   {vtL, {LaTeX -> "\\nu_\\tau"}},
   {q, {LaTeX -> "q"}},
   {l, {LaTeX -> "l"}},
   {d, {LaTeX -> "d"}},
   {u, {LaTeX -> "u"}},
   {e, {LaTeX -> "e"}}
};
