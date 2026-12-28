#!/bin/sh

# Compares the top-quark pole mass of the CMSSMCKM with non-trivial
# CKM mixing to that of the CMSSM at the same CMSSM point.
#
# In the CMSSMCKM the up-type Yukawa coupling mixes the quark flavours
# in the interaction basis.  The (S)QCD corrections to the top-quark
# pole mass must be applied to the top quark mass eigenstate.  Applied
# to the element (3,3) of the mass matrix in the interaction basis (a
# bug fixed in PR #1010), they shifted m_t(pole) by -2.3 MeV
# (relative 1.3e-5) with respect to the CMSSM at this point.  With the
# correct treatment the two models differ only by the electroweak
# effects of the CKM mixing, about 0.13 MeV (relative 8e-7).

BASEDIR=$(dirname $0)
UTILSDIR=${BASEDIR}/../utils

numdiff_cmd="$UTILSDIR/numdiff.sh"
print_block="$UTILSDIR/print_slha_block.awk"
cmssm_exe="$BASEDIR/../models/CMSSM/run_CMSSM.x"
cmssmckm_exe="$BASEDIR/../models/CMSSMCKM/run_CMSSMCKM.x"
cmssm_output="$BASEDIR/test_CMSSMCKM_CMSSM_top_pole_mass_CMSSM.out.spc"
cmssmckm_output="$BASEDIR/test_CMSSMCKM_CMSSM_top_pole_mass_CMSSMCKM.out.spc"
rel_error="3e-6"

awk_cmd=$(command -v awk)

if [ -z "$awk_cmd" ]; then
    echo "Error: awk command not found"
    exit 1
fi

if test ! -x "$cmssm_exe"; then
    echo "Error: CMSSM spectrum generator not found: $cmssm_exe"
    exit 1
fi

if test ! -x "$cmssmckm_exe"; then
    echo "Error: CMSSMCKM spectrum generator not found: $cmssmckm_exe"
    exit 1
fi

common_input=$(cat <<EOF
Block MODSEL
    6   3                    # quark and lepton flavour violation
Block FlexibleSUSY
    0   1.000000000e-05      # precision goal
    1   0                    # max. iterations (0 = automatic)
    2   1                    # algorithm (1 = two_scale)
    3   1                    # calculate SM pole masses
    4   2                    # pole mass loop order
    5   2                    # EWSB loop order
    6   3                    # beta-functions loop order
    7   2                    # threshold corrections loop order
   13   1                    # Top pole mass QCD corrections (1 = 2L)
   15   0                    # calculate observables
   31   0                    # loop library (0 = softsusy)
Block FlexibleDecay
    0   0                    # calculate decays
Block SMINPUTS
    1   1.279340000e+02      # alpha^(-1) SM MSbar(MZ)
    2   1.166378700e-05      # G_Fermi
    3   1.176000000e-01      # alpha_s(MZ) SM MSbar
    4   9.118760000e+01      # MZ(pole)
    5   4.200000000e+00      # mb(mb) SM MSbar
    6   1.733000000e+02      # mtop(pole)
    7   1.777000000e+00      # mtau(pole)
EOF
)

# m0 = 125 GeV, m12 = 500 GeV, tan(beta) = 10, sign(mu) = 1, A0 = 0
cmssm_input=$(cat <<EOF
$common_input
Block MINPAR
    1   125                  # m0
    2   500                  # m12
    3   10                   # TanBeta
    4   1                    # SignMu
    5   0                    # Azero
EOF
)

# the same point in the CMSSMCKM, with non-trivial CKM mixing
cmssmckm_input=$(cat <<EOF
$common_input
Block VCKMIN
    1   2.272000000e-01      # lambda(MZ) SM DR-bar
    2   8.180000000e-01      # A(MZ) SM DR-bar
    3   2.210000000e-01      # rhobar(MZ) SM DR-bar
    4   0                    # etabar(MZ) SM DR-bar
Block MINPAR
    3   10                   # TanBeta
    4   1                    # SignMu
Block EXTPAR
   21   15625                # mHd2 = m0^2
   22   15625                # mHu2 = m0^2
Block MSOFTIN
    1   500                  # MassB = m12
    2   500                  # MassWB = m12
    3   500                  # MassG = m12
Block MSQ2IN
    1   1   15625            # mq2(1,1) = m0^2
    2   2   15625            # mq2(2,2) = m0^2
    3   3   15625            # mq2(3,3) = m0^2
Block MSU2IN
    1   1   15625            # mu2(1,1) = m0^2
    2   2   15625            # mu2(2,2) = m0^2
    3   3   15625            # mu2(3,3) = m0^2
Block MSD2IN
    1   1   15625            # md2(1,1) = m0^2
    2   2   15625            # md2(2,2) = m0^2
    3   3   15625            # md2(3,3) = m0^2
Block MSL2IN
    1   1   15625            # ml2(1,1) = m0^2
    2   2   15625            # ml2(2,2) = m0^2
    3   3   15625            # ml2(3,3) = m0^2
Block MSE2IN
    1   1   15625            # me2(1,1) = m0^2
    2   2   15625            # me2(2,2) = m0^2
    3   3   15625            # me2(3,3) = m0^2
EOF
)

# prints the top-quark pole mass from the block MASS
print_mt_pole() {
    $awk_cmd -f "$print_block" -v block=MASS -v omit_comments=1 \
        | $awk_cmd '$1 == 6 { print $2 }'
}

echo "running CMSSM ..."
echo "$cmssm_input" | $cmssm_exe --slha-input-file=- --slha-output-file="$cmssm_output"
echo "done ($?)"

echo "running CMSSMCKM ..."
echo "$cmssmckm_input" | $cmssmckm_exe --slha-input-file=- --slha-output-file="$cmssmckm_output"
echo "done ($?)"

mt_cmssm=$(print_mt_pole < "$cmssm_output")
mt_cmssmckm=$(print_mt_pole < "$cmssmckm_output")

echo "M_t(pole) in the CMSSM   : $mt_cmssm"
echo "M_t(pole) in the CMSSMCKM: $mt_cmssmckm"

if [ -z "$mt_cmssm" ] || [ -z "$mt_cmssmckm" ]; then
    echo "Error: top-quark pole mass not found in the output"
    echo ""
    echo "Test result: FAIL"
    exit 1
fi

exit_code=0

echo "$mt_cmssm" > "$cmssm_output"
echo "$mt_cmssmckm" > "$cmssmckm_output"

if ! $numdiff_cmd --relative-tolerance=$rel_error "$cmssm_output" "$cmssmckm_output"; then
    echo "Error: the top-quark pole masses differ by more than ${rel_error} (relative)"
    echo ""
    echo "Test result: FAIL"
    exit_code=1
else
    echo ""
    echo "Test result: OK"
fi

exit $exit_code
