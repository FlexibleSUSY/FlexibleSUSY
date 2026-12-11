ParameterDefinitions = {

{g1,        { Description -> "Hypercharge-Coupling"}},
{g2,        { Description -> "Left-Coupling"}},
{g3,        { Description -> "Strong-Coupling"}},
{AlphaS,    { Description -> "Alpha Strong"}},
{e,         { Description -> "electric charge"}},

{Gf,        { Description -> "Fermi's constant"}},
{aEWinv,    { Description -> "inverse weak coupling constant at mZ"}},

{Yu,        { Description -> "Up-Yukawa-Coupling",
              DependenceNum ->  Sqrt[2]/v* {{Mass[Fu,1],0,0},
                                            {0, Mass[Fu,2],0},
                                            {0, 0, Mass[Fu,3]}}}},

{Yd,        { Description -> "Down-Yukawa-Coupling",
              DependenceNum ->  Sqrt[2]/v* {{Mass[Fd,1],0,0},
                                            {0, Mass[Fd,2],0},
                                            {0, 0, Mass[Fd,3]}}}},

(* no DependenceNum: the light lepton masses also depend on the
   vector-like lepton couplings *)
{Ye,        { Description -> "Lepton-Yukawa-Coupling"}},

{mu2,       { Description -> "SM Mu Parameter",
              OutputName -> m2SM}},
{\[Lambda], { Description -> "SM Higgs Selfcouplings",
              DependenceNum -> Mass[hh]^2/(v^2)}},
{v,         { Description -> "EW-VEV",
              DependenceNum -> Sqrt[4*Mass[VWp]^2/(g2^2)],
              DependenceSPheno -> None,
              OutputName -> vvSM}},

{ThetaW,    { Description -> "Weinberg-Angle",
              DependenceNum -> ArcSin[Sqrt[1 - Mass[VWp]^2/Mass[VZ]^2]]}},

{ZZ,        { Description -> "Photon-Z Mixing Matrix"}},
{ZW,        { Description -> "W Mixing Matrix",
              Dependence ->   1/Sqrt[2] {{1, 1},
                                         {\[ImaginaryI],-\[ImaginaryI]}} }},

{Vu,        { Description ->"Left-Up-Mixing-Matrix"}},
{Vd,        { Description ->"Left-Down-Mixing-Matrix"}},
{Uu,        { Description ->"Right-Up-Mixing-Matrix"}},
{Ud,        { Description ->"Right-Down-Mixing-Matrix"}},
{Ve,        { Description ->"Left-Lepton-Mixing-Matrix"}},
{Ue,        { Description ->"Right-Lepton-Mixing-Matrix"}},

(* vector-like leptons *)

{YVL,       { Description -> "Yukawa coupling SM lepton doublet - VL singlet",
              LaTeX -> "\\lambda_L",
              OutputName -> YVL,
              LesHouches -> YVL }},

{YVE,       { Description -> "Yukawa coupling VL doublet - SM lepton singlet",
              LaTeX -> "\\lambda_E",
              OutputName -> YVE,
              LesHouches -> YVE }},

{lamVL,     { Description -> "Yukawa coupling VL doublet - VL singlet",
              LaTeX -> "\\lambda",
              OutputName -> lamVL,
              LesHouches -> {VLLYUK, 1} }},

{lamVLb,    { Description -> "Yukawa coupling VL doublet - VL singlet (opposite chiralities)",
              LaTeX -> "\\bar{\\lambda}",
              OutputName -> lamVLb,
              LesHouches -> {VLLYUK, 2} }},

{MVL,       { Description -> "Mass of the VL lepton doublet",
              LaTeX -> "M_L",
              OutputName -> MVL,
              LesHouches -> {VLLMASS, 1} }},

{MVE,       { Description -> "Mass of the VL lepton singlet",
              LaTeX -> "M_E",
              OutputName -> MVE,
              LesHouches -> {VLLMASS, 2} }}

};
