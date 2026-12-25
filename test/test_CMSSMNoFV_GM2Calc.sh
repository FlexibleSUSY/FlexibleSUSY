#!/bin/sh

# directory of this script
BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"
FSCONFIG="$BASEDIR/../flexiblesusy-config"
CMSSMNoFV_EXE="${BASEDIR}/../models/CMSSMNoFV/run_CMSSMNoFV.x"
SLHA_IN="${BASEDIR}/../models/CMSSMNoFV/LesHouches.in.CMSSMNoFV"
SLHA_OUT="${BASEDIR}/test_CMSSMNoFV_GM2Calc.out.spc"

if [ -e GM2Calc.pc ] ; then
    # shellcheck disable=SC2046
    eval $(grep '^prefix=' GM2Calc.pc)
    # shellcheck disable=SC2154
    GM2CALC_EXE="${prefix}/bin/gm2calc.x"
elif [ -e gm2calc.pc ] ; then
    # shellcheck disable=SC2046
    eval $(grep '^prefix=' gm2calc.pc)
    # shellcheck disable=SC2154
    GM2CALC_EXE="${prefix}/bin/gm2calc.x"
fi

if [ ! -x "${GM2CALC_EXE}" ] ; then
    echo "Cannot find GM2Calc executable in ${GM2CALC_EXE}"
    echo "Skipping test."
    exit
fi

[ "$("$FSCONFIG" --with-CMSSMNoFV)" = yes ] && [ -x "${CMSSMNoFV_EXE}" ] || {
    echo "Error: CMSSMNoFV needs to be build!"
    exit 1;
}

[ "$("$FSCONFIG" --enable-gm2calc)" = yes ] || {
    echo "Error: FlexibleSUSY must be configured with GM2Calc!"
    exit 1;
}

# calculate amu at 1-loop with FS
{ cat "${SLHA_IN}";
  cat <<EOF
Block FlexibleSUSY
    15  1   # calculate all observables
    32  1   # 1-loop calculation of amu
EOF
  } | run_sg "${CMSSMNoFV_EXE}" - "${SLHA_OUT}" || exit 1

alpha_em_MZ_inv=$(slha_entry "${SLHA_OUT}" SMINPUTS 1)

alpha_em_MZ=$(awk -v x="${alpha_em_MZ_inv}" 'BEGIN { printf "%.17g", 1/x }')

alpha_em_0=$(slha_entry "${SLHA_OUT}" FlexibleSUSYInput 0)

amu_1l_fs=$(slha_entry "${SLHA_OUT}" FlexibleSUSYLowEnergy 0)
damu_1l_fs=$(slha_entry "${SLHA_OUT}" FlexibleSUSYLowEnergy 1)

# calculate amu at 2-loop with FS
{ cat "${SLHA_IN}";
  cat <<EOF
Block FlexibleSUSY
    15  1   # calculate all observables
    32  2   # 2-loop calculation of amu
EOF
  } | run_sg "${CMSSMNoFV_EXE}" - "${SLHA_OUT}" || exit 1

amu_2l_fs=$(slha_entry "${SLHA_OUT}" FlexibleSUSYLowEnergy 0)
damu_2l_fs=$(slha_entry "${SLHA_OUT}" FlexibleSUSYLowEnergy 1)

amu_2l_gm2calc_fs=$(slha_entry "${SLHA_OUT}" FlexibleSUSYLowEnergy 2)

# calculate amu at 2-loop with GM2Calc
amu_2l_gm2calc=$({ cat <<EOF
Block GM2CalcConfig
     1  2  # loop order
     0  0  # minimal output
     4  0  # verbose output
Block GM2CalcInput
     1  ${alpha_em_MZ}  # alpha(MZ) [1L]
     2  ${alpha_em_0}   # alpha(0)  [2L]
EOF
  cat "${SLHA_OUT}";
      } | "${GM2CALC_EXE}" --slha-input-file=-)

[ $? = 0 ] || {
    echo "Error: ${GM2CALC_EXE} failed!"
    exit 1
}

# calculate amu at 1-loop with GM2Calc
amu_1l_gm2calc=$({ cat <<EOF
Block GM2CalcConfig
     1  1  # loop order
     0  0  # minimal output
     4  0  # verbose output
Block GM2CalcInput
     1  ${alpha_em_MZ}  # alpha(MZ) [1L]
     2  ${alpha_em_0}   # alpha(0)  [2L]
EOF
  cat "${SLHA_OUT}";
      } | "${GM2CALC_EXE}" --slha-input-file=-)

[ $? = 0 ] || {
    echo "Error: ${GM2CALC_EXE} failed!"
    exit 1
}

errors=0

### test 2L GM2Calc vs. embedded 2L GM2Calc

# Vanilla GM2Calc reads the sfermion pole masses from the MASS block,
# which contains the mass eigenvalues, as the embedded GM2Calc uses
# them (model.get_physical()).  (Before the SLHA-1 masses were moved
# to the block MASSSLHA1, they replaced the MASS block, and the two
# results differed by about 1e-5.)

check_close "amu(2L) of embedded and original GM2Calc" "${amu_2l_gm2calc_fs}" "${amu_2l_gm2calc}" "0.000001" || errors=1

### test 1L FlexibleSUSY vs. 1L GM2Calc

check_close "amu(1L) of GM2Calc and FlexibleSUSY" "${amu_1l_gm2calc}" "${amu_1l_fs}" "0.005" || errors=1

### test 2L FlexibleSUSY vs. embedded 2L GM2Calc

check_close "amu(2L) of embedded GM2Calc and FlexibleSUSY" "${amu_2l_gm2calc_fs}" "${amu_2l_fs}" "0.05" || errors=1

### test uncertainties

check_less "uncertainties of amu(2L) and amu(1L)" "${damu_2l_fs}" "${damu_1l_fs}" || errors=1

echo "FlexibleSUSY 1L    : amu = ${amu_1l_fs} +/- ${damu_1l_fs}"
echo "FlexibleSUSY 2L    : amu = ${amu_2l_fs} +/- ${damu_2l_fs}"
echo "original GM2Calc 1L: amu = ${amu_1l_gm2calc}"
echo "original GM2Calc 2L: amu = ${amu_2l_gm2calc}"
echo "embedded GM2Calc 2L: amu = ${amu_2l_gm2calc_fs}"

if test $errors -eq 0 ; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
fi

exit ${errors}
