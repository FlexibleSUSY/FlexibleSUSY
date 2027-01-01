#!/bin/bash

# This test compares the real CMSSM with the complex CMSSM (cCMSSM)
# for real input parameters

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"
UTILSDIR=${BASEDIR}/../utils

cmssm_input=$(
    cat "$BASEDIR/../model_files/CMSSM/LesHouches.in.CMSSM"
    cat <<EOF
Block FlexibleSUSY
    6   2                    # beta-functions loop order
Block FlexibleDecay
    0   0                    # calculate decays (they would switch on the SM pole masses in the CMSSM only)
EOF
    )
cmssm_output="$BASEDIR/test_cCMSSM_CMSSM.out.spc"
ccmssm_output="$BASEDIR/test_cCMSSM_cCMSSM.out.spc"

sed_cmd=`command -v sed`
awk_cmd=`command -v awk`
cmssm_exe="$BASEDIR/../models/CMSSM/run_CMSSM.x"
ccmssm_exe="$BASEDIR/../models/cCMSSM/run_cCMSSM.x"

if [ -z "$sed_cmd" ]; then
    echo "Error: sed command not found"
    exit 1
fi
if [ -z "$awk_cmd" ]; then
    echo "Error: awk command not found"
    exit 1
fi
if test ! -x "$cmssm_exe"; then
    echo "Error: CMSSM spectrum generator not found: $cmssm_exe"
    exit 1
fi
if test ! -x "$ccmssm_exe"; then
    echo "Error: cCMSSM spectrum generator not found: $ccmssm_exe"
    exit 1
fi

# applies abs to every entry in every line that does not start with `B'
apply_abs() {
    local bc_friendly

    while read line ; do
        case "${line}" in
            B*)
                printf "%s\n" "${line}"
                continue ;;
            *)
                for entry in ${line} ; do
                    # convert scientific notation to bc friendly input
                    bc_friendly=$(echo "${entry}" | $sed_cmd -e 's/[eE]/\*10\^/' | $sed_cmd -e 's/\^+/\^/')
                    # apply abs
                    printf "%s " "$(echo  "scale=15; abs(${bc_friendly})" | bc "${BASEDIR}/abs.bc")"
                done
                printf "\n"
                continue ;;
            esac
    done
}

remove_comments() {
    $sed_cmd -e 's/ *#\(.*\)//'
}

# prints an SLHA block without comments
print_block() {
    $awk_cmd -f "$UTILSDIR/print_slha_block.awk" -v block="$2" -v omit_comments=1 "$1" | remove_comments
}

# prints the blocks to compare, always in the same order
print_blocks_to_compare() {
    local block

    for block in GAUGE YU YD YE TU TD TE MSQ2 MSU2 MSD2 MSL2 MSE2 Phases \
                 FlexibleSUSYOutput ALPHA HMIX Au Ad Ae MSOFT ; do
        print_block "$1" "$block"
    done
    print_block "$1" MASS | apply_abs
}

# generate CMSSM point
echo -n "running CMSSM point ... "
echo "$cmssm_input" | run_sg "$cmssm_exe" - "$cmssm_output" || exit 1
echo "done"
echo "CMSSM SLHA output file: $cmssm_output"

# generate cCMSSM point
echo -n "running cCMSSM point ... "
echo "$cmssm_input" | run_sg "$ccmssm_exe" - "$ccmssm_output" || exit 1
echo "done"
echo "cCMSSM SLHA output file: $ccmssm_output"

# extract blocks that we want to compare
echo "$(print_blocks_to_compare "$cmssm_output")" > "$cmssm_output"
echo "$(print_blocks_to_compare "$ccmssm_output")" > "$ccmssm_output"

echo ""
echo "comparing files: $cmssm_output and $ccmssm_output ..."

check_files_close 0 0 "$cmssm_output" "$ccmssm_output"
