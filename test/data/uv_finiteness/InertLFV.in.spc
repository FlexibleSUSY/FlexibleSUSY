Block SPINFO
     1   FlexibleSUSY
     2   2.9.0
     5   InertLFV
     9   4.15.5
Block MODSEL                 # Select model
#   12    1000                # DRbar parameter output scale (GeV)
Block FlexibleSUSY
    0   1.000000000e-04      # precision goal
    1   0                    # max. iterations (0 = automatic)
    2   0                    # solver (0 = all, 1 = two_scale, 2 = semi_analytic)
    3   0                    # calculate SM pole masses
    4   4                    # pole mass loop order
    5   4                    # EWSB loop order
    6   4                    # beta-functions loop order
    7   4                    # threshold corrections loop order
    8   1                    # Higgs 2-loop corrections O(alpha_t alpha_s)
    9   1                    # Higgs 2-loop corrections O(alpha_b alpha_s)
   10   1                    # Higgs 2-loop corrections O((alpha_t + alpha_b)^2)
   11   1                    # Higgs 2-loop corrections O(alpha_tau^2)
   12   0                    # force output
   13   3                    # Top quark 2-loop corrections QCD (0 = 1L, 1 = 2L, 2 = 3L, 3 = 4L)
   14   1.000000000e-11      # beta-function zero threshold
   15   1                    # calculate all observables
   16   0                    # force positive majorana masses
   17   0                    # pole mass renormalization scale (0 = SUSY scale)
   18   0                    # pole mass renormalization scale in the EFT (0 = min(SUSY scale, Mt))
   19   0                    # EFT matching scale (0 = SUSY scale)
   20   2                    # EFT loop order for upwards matching
   21   1                    # EFT loop order for downwards matching
   22   0                    # EFT index of SM-like Higgs in the BSM model
   23   1                    # calculate BSM pole masses
   24   124111421            # individual threshold correction loop orders
   25   0                    # ren. scheme for Higgs 3L corrections (0 = DR', 1 = MDR', 2 = H3m)
   26   1                    # Higgs 3-loop corrections O(alpha_t alpha_s^2)
   27   1                    # Higgs 3-loop corrections O(alpha_b alpha_s^2)
   28   1                    # Higgs 3-loop corrections O(alpha_t^2 alpha_s)
   29   1                    # Higgs 3-loop corrections O(alpha_t^3)
   30   1                    # Higgs 4-loop corrections O(alpha_t alpha_s^3)
   28   1                    # Higgs 3-loop corrections O(alpha_t^2 alpha_s)
   29   1                    # Higgs 3-loop corrections O(alpha_t^3)
   30   1                    # Higgs 4-loop corrections O(alpha_t alpha_s^3)
   31   1                    # loop library (0 = softsusy)
   32   2                    # loop level to calculate AMM
Block FlexibleSUSYInput
    0   0.00729735           # alpha_em(0)
    1   125.09               # Mh pole
Block SMINPUTS               # Standard Model inputs
    1   1.279160000e+02      # alpha^(-1) SM MSbar(MZ)
    2   1.166378700e-05      # G_Fermi
    3   1.184000000e-01      # alpha_s(MZ) SM MSbar
    4   9.118760000e+01      # MZ(pole)
    5   4.180000000e+00      # mb(mb) SM MSbar
    6   1.733400000e+02      # mtop(pole)
    7   1.776990000e+00      # mtau(pole)
    8   0.000000000e+00      # mnu3(pole)
    9   80.385               # MW pole
   11   5.109989020e-04      # melectron(pole)
   12   0.000000000e+00      # mnu1(pole)
   13   1.056583715e-01      # mmuon(pole)
   14   0.000000000e+00      # mnu2(pole)
   21   4.750000000e-03      # md(2 GeV) MS-bar
   22   2.400000000e-03      # mu(2 GeV) MS-bar
   23   1.040000000e-01      # ms(2 GeV) MS-bar
   24   1.270000000e+00      # mc(mc) MS-bar
Block FlexibleDecay
    0   1                    # calculate decays (0 = no, 1 = yes)
    1   1e-5                 # minimum BR to print
    2   41                   # include higher order corrections in decays SM|BSM (0 = LO, 1 = NLO, 2 = NNLO, 3 = N^3LO, 4 = N^4LO)
    3   1                    # use Thomson alpha(0) instead of alpha(m) in decays to γγ and γZ
    4   2                    # off-shell decays into VV pair
    5   1                    # print loop-induced Higgs couplings
    6   0                    # calculate Higgs effc normalized to SM
    7   0                    # call HiggsTools
    8   0                    # call Lilith
Block MINPAR
     1     1.29000000E-01   # Lambda1IN
     2     1.00000000E-01   # Lambda2IN
     3     1.00000000E-01   # Lambda3IN
     4     1.00000000E-01   # Lambda4IN
     5    -3.00000000E-01   # Lambda5IN
     6     2.50000000E+05   # MHUIN
Block XEIN
  1  1     1.00000000E-02   # XeInput(1,1)
  1  2     1.00000000E-02   # XeInput(1,2)
  1  3     5.00000000E-01   # XeInput(1,3)
  2  1     1.00000000E-02   # XeInput(2,1)
  2  2     0.00000000E+00   # XeInput(2,2)
  2  3     5.00000000E-01   # XeInput(2,3)
  3  1     5.00000000E-01   # XeInput(3,1)
  3  2     5.00000000E-01   # XeInput(3,2)
  3  3     0.00000000E+00   # XeInput(3,3)
Block gauge Q= 9.11876000E+01
     1     3.57180038E-01   # g1 * 0.7745966692414834
     2     6.50631410E-01   # g2
     3     1.21498367E+00   # g3
Block Yu Q= 9.11876000E+01
  1  1     7.83495969E-06   # Yu(1,1)
  1  2     0.00000000E+00   # Yu(1,2)
  1  3     0.00000000E+00   # Yu(1,3)
  2  1     0.00000000E+00   # Yu(2,1)
  2  2     3.56671714E-03   # Yu(2,2)
  2  3     0.00000000E+00   # Yu(2,3)
  3  1     0.00000000E+00   # Yu(3,1)
  3  2     0.00000000E+00   # Yu(3,2)
  3  3     9.72012375E-01   # Yu(3,3)
Block Yd Q= 9.11876000E+01
  1  1     1.55791206E-05   # Yd(1,1)
  1  2     0.00000000E+00   # Yd(1,2)
  1  3     0.00000000E+00   # Yd(1,3)
  2  1     0.00000000E+00   # Yd(2,1)
  2  2     3.41100746E-04   # Yd(2,2)
  2  3     0.00000000E+00   # Yd(2,3)
  3  1     0.00000000E+00   # Yd(3,1)
  3  2     0.00000000E+00   # Yd(3,2)
  3  3     1.62605688E-02   # Yd(3,3)
Block Ye Q= 9.11876000E+01
  1  1     3.56763348E-06   # Ye(1,1)
  1  2     0.00000000E+00   # Ye(1,2)
  1  3     0.00000000E+00   # Ye(1,3)
  2  1     0.00000000E+00   # Ye(2,1)
  2  2     5.90434177E-04   # Ye(2,2)
  2  3     0.00000000E+00   # Ye(2,3)
  3  1     0.00000000E+00   # Ye(3,1)
  3  2     0.00000000E+00   # Ye(3,2)
  3  3     9.88631182E-03   # Ye(3,3)
Block XE Q= 9.11876000E+01
  1  1     1.00000000E-02   # Xe(1,1)
  1  2     1.00000000E-02   # Xe(1,2)
  1  3     5.00000000E-01   # Xe(1,3)
  2  1     1.00000000E-02   # Xe(2,1)
  2  2     0.00000000E+00   # Xe(2,2)
  2  3     5.00000000E-01   # Xe(2,3)
  3  1     5.00000000E-01   # Xe(3,1)
  3  2     5.00000000E-01   # Xe(3,2)
  3  3     0.00000000E+00   # Xe(3,3)
Block MSOFT Q= 9.11876000E+01
    21    -7.99611610E+03   # MHD
    22     2.50000000E+05   # MHU
Block HMIX Q= 9.11876000E+01
     3     2.48968665E+02   # v
Block HDM Q= 9.11876000E+01
     1     1.29000000E-01   # Lambda1
     2     1.00000000E-01   # Lambda2
     3     1.00000000E-01   # Lambda3
     4     1.00000000E-01   # Lambda4
     5    -3.00000000E-01   # Lambda5
Block MASS
        24     8.03548976E+01   # VWp
        36     5.14421444E+02   # A0
        35     4.95449739E+02   # H0
        37     5.08328751E+02   # Hp(2)
Block CHARGEMIX
  1  1     3.33623399E-10   # ZP(1,1)
  1  2     1.00000000E+00   # ZP(1,2)
  2  1     1.00000000E+00   # ZP(2,1)
  2  2    -3.33623399E-10   # ZP(2,2)
Block FlexibleSUSYLowEnergy Q= 9.11876000E+01
    26     2.07890901E-04   # BR(Fe2 -> Fe1 VP)
    30     1.51764368E-06   # BR(Fe(2)->Fe(1)Fe(1)barFe(1)) for All at 1 loop
    31     1.54150536E-06   # BR(Fe(2)->Fe(1)Fe(1)barFe(1)) for Vectors at 1 loop
    32     1.54148194E-06   # BR(Fe(2)->Fe(1)Fe(1)barFe(1)) for Scalars at 1 loop
    33     1.51758849E-06   # BR(Fe(2)->Fe(1)Fe(1)barFe(1)) for Boxes at 1 loop
    34     2.89103541E-10   # BR(Fe(2)->Fe(1)Fe(1)barFe(1)) for All at 0 loop
    40     5.68342448E-08   # CR(Fe(2)->Fe(1)) in Al for All at 1 loop
    41     5.68388040E-08   # CR(Fe(2)->Fe(1)) in Al for Vectors at 1 loop
    42     0.00000000E+00   # CR(Fe(2)->Fe(1)) in Al for All at 0 loop
