#!/bin/sh

# Checks that an error on a parallel subkernel stops the code generation
# (Utils`ParallelMapOrQuit) instead of repeating the evaluation on new
# subkernels without end (bug 329), and that Utils`ParallelEvaluateOrQuit
# stops it instead of going on with $Failed.  Without free subkernel
# licences the map runs sequentially on the main kernel, which must fail as
# well; the eval modes then only check that nothing fails.

BASEDIR="$(dirname $0)"
FSCONFIG="${BASEDIR}/../flexiblesusy-config"
MATH="${MATH_CMD:-$(${FSCONFIG} --math-cmd)}"
METADIR="$(cd "${BASEDIR}/../meta" && pwd)"

# a hanging test is a failure, not a hanging test suite
TIMEOUT=""
command -v timeout > /dev/null 2>&1 && TIMEOUT="timeout -k 10 600"

errors=0

# $1: mode (ok, assert, exit, evalok, evalassert, evalkill),
# $2: expected exit status (0 or nonzero),
# $3: text the output must contain
run_mode() {
    mode="$1"
    expected="$2"
    text="$3"
    output=$(printf "%s" "
AppendTo[\$Path, \"${METADIR}\"];
Needs[\"Utils\`\"];
FlexibleSUSY\`FSEnableParallelism = True;
testFail::bad = \"bad input \`1\`\";
testF[x_] := (If[x == 3, Utils\`AssertOrQuit[False, testFail::bad, x]]; x^2);
testG[x_] := (If[x == 3, Exit[2]]; x^2);
opts = \"ParallelMapOptions\" -> {DistributedContexts -> All, Method -> \"FinestGrained\"};
Switch[\"${mode}\",
   \"ok\", Print[\"result: \", Last @ Utils\`ParallelOrSequentialMap[#^2&, Range[6], \"the test step\"]],
   \"assert\", Utils\`ParallelOrSequentialMap[testF, Range[6], \"the test step\", opts],
   \"exit\", Utils\`ParallelOrSequentialMap[testG, Range[6], \"the test step\", opts],
   \"evalok\", LaunchKernels[]; Print[\"result: \", If[\$KernelCount > 0,
      Union @ Utils\`ParallelEvaluateOrQuit[1 + 1, \"the test step\"], {2}]],
   \"evalassert\", LaunchKernels[]; If[\$KernelCount > 0,
      Utils\`ParallelEvaluateOrQuit[Print[\"bad input 3\"]; Quit[1], \"the test step\", First[Kernels[]]],
      Print[\"bad input 3\"]; Quit[1]],
   \"evalkill\", LaunchKernels[]; If[\$KernelCount > 0,
      Utils\`ParallelEvaluateOrQuit[Run[\"kill -9 \" <> ToString[\$ProcessID]], \"the test step\", First[Kernels[]]],
      Print[\"failed on a parallel subkernel\"]; Quit[1]]
];
Print[\"map returned\"];
Quit[0]
" | ${TIMEOUT} "$MATH" 2>&1)
    status=$?

    if [ "x${expected}" = x0 ]; then
        [ "x${status}" = x0 ] || {
            echo "Error: mode ${mode}: exit status ${status}, expected 0"
            errors=$((errors + 1))
        }
    else
        [ "x${status}" != x0 ] || {
            echo "Error: mode ${mode}: exit status 0, expected an error"
            errors=$((errors + 1))
        }
        [ "x${status}" != x124 ] || {
            echo "Error: mode ${mode}: timed out"
            errors=$((errors + 1))
        }
        case "${output}" in
            *"map returned"*)
                echo "Error: mode ${mode}: the map returned after an error"
                errors=$((errors + 1)) ;;
        esac
    fi

    case "${output}" in
        *"${text}"*) ;;
        *)
            echo "Error: mode ${mode}: output doesn't contain \"${text}\""
            errors=$((errors + 1)) ;;
    esac

    echo "mode ${mode}: exit status ${status}"
    echo "${output}" | grep -v -e 'mathpass' -e 'Invalid password' -e '^$'
    echo
}

run_mode ok     0 "result: {1, 4, 9, 16, 25, 36}"
run_mode assert 1 "bad input 3"
run_mode exit   1 ""
run_mode evalok     0 "result: {2}"
run_mode evalassert 1 "bad input 3"
run_mode evalkill   1 "failed on a parallel subkernel"

if [ "${errors}" -eq 0 ]; then
    echo "Test result: OK"
else
    echo "Test result: FAILED (${errors} errors)"
fi

exit ${errors}
