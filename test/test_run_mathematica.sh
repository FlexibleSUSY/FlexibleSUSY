#!/bin/sh

# Tests config/run_mathematica.sh with a fake kernel: the limit on the
# number of kernels running at once (slots), that a slot of a killed
# process is taken over, the exit status, and the retries while the
# licence has no free kernel.

BASEDIR=$(dirname "$0")
run_math="$BASEDIR/../config/run_mathematica.sh"
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/test_run_mathematica.XXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT

errors=0

fail() {
    echo "FAIL: $*"
    errors=$((errors + 1))
}

# A fake kernel: reads `Get["<script>"]; Quit[]` from stdin and runs
# <script> as a shell script.  It records the largest number of fake
# kernels that ran at once in $tmpdir/max.
fake_kernel="$tmpdir/fake_kernel"
cat > "$fake_kernel" <<EOF
#!/bin/sh
script=\$(sed 's/^Get\\["\\(.*\\)"\\].*/\\1/')
echo "In[1]:="
until mkdir "$tmpdir/lock" 2>/dev/null; do sleep 0.05; done
n=\$(( \$(cat "$tmpdir/running" 2>/dev/null || echo 0) + 1 ))
echo \$n > "$tmpdir/running"
[ \$n -gt \$(cat "$tmpdir/max" 2>/dev/null || echo 0) ] && echo \$n > "$tmpdir/max"
rmdir "$tmpdir/lock" 2>/dev/null
. "\$script"
status=\$?
until mkdir "$tmpdir/lock" 2>/dev/null; do sleep 0.05; done
echo \$(( \$(cat "$tmpdir/running") - 1 )) > "$tmpdir/running"
rmdir "$tmpdir/lock"
exit \$status
EOF
chmod +x "$fake_kernel"

sleep_script="$tmpdir/sleep.m"
echo 'sleep 1' > "$sleep_script"
exit3_script="$tmpdir/exit3.m"
echo 'exit 3' > "$exit3_script"

export RUN_MATHEMATICA_SLOTS_DIR="$tmpdir/slots"
export RUN_MATHEMATICA_WAIT=0.2
unset RUN_MATHEMATICA_KERNELS RUN_MATHEMATICA_MAX_KERNELS

### exit status of the kernel is passed on, the slot is freed
sh "$run_math" "$fake_kernel" "$exit3_script" > /dev/null 2>&1
status=$?
[ $status -eq 3 ] || fail "exit status $status, expected 3"

RUN_MATHEMATICA_MAX_KERNELS=2 sh "$run_math" "$fake_kernel" "$exit3_script" > /dev/null 2>&1
[ -z "$(ls "$RUN_MATHEMATICA_SLOTS_DIR" 2>/dev/null)" ] || fail "slot not freed after the kernel exited"

### at most RUN_MATHEMATICA_MAX_KERNELS kernels at once
run_parallel() {
    rm -f "$tmpdir/max" "$tmpdir/running"
    pids=""
    for i in 1 2 3 4 5; do
        sh "$run_math" "$fake_kernel" "$sleep_script" > "$tmpdir/out$i" 2>&1 &
        pids="$pids $!"
    done
    for p in $pids; do
        wait "$p" || fail "a kernel run failed"
    done
    cat "$tmpdir/max"
}

max=$(RUN_MATHEMATICA_MAX_KERNELS=2 run_parallel)
[ "$max" = 2 ] || fail "with 2 slots, $max kernels ran at once, expected 2"

### RUN_MATHEMATICA_KERNELS overrides RUN_MATHEMATICA_MAX_KERNELS
max=$(RUN_MATHEMATICA_MAX_KERNELS=2 RUN_MATHEMATICA_KERNELS=1 run_parallel)
[ "$max" = 1 ] || fail "with RUN_MATHEMATICA_KERNELS=1, $max kernels ran at once, expected 1"

### no limit without a number of slots
max=$(run_parallel)
[ "$max" = 5 ] || fail "without a limit, $max kernels ran at once, expected 5"

### a slot of a process that has exited is taken over
mkdir -p "$RUN_MATHEMATICA_SLOTS_DIR/slot1"
sh -c 'exit 0' &
dead_pid=$!
wait $dead_pid
echo $dead_pid > "$RUN_MATHEMATICA_SLOTS_DIR/slot1/pid"
RUN_MATHEMATICA_MAX_KERNELS=1 RUN_MATHEMATICA_TRIES=1 sh "$run_math" "$fake_kernel" "$exit3_script" > /dev/null 2>&1 &
pid=$!
( sleep 5; kill $pid 2>/dev/null ) &
watchdog=$!
wait $pid
status=$?
kill $watchdog 2>/dev/null
[ $status -eq 3 ] || fail "stale slot: exit status $status, expected 3 (blocked on the slot?)"

### retries while the licence has no free kernel
no_licence_kernel="$tmpdir/no_licence_kernel"
cat > "$no_licence_kernel" <<EOF
#!/bin/sh
cat > /dev/null
n=\$(( \$(cat "$tmpdir/tries" 2>/dev/null || echo 0) + 1 ))
echo \$n > "$tmpdir/tries"
if [ \$n -lt 3 ]; then
    echo "cannot find a valid password"
    exit 63
fi
echo "In[1]:="
exit 0
EOF
chmod +x "$no_licence_kernel"
rm -f "$tmpdir/tries"
RUN_MATHEMATICA_TRIES=5 sh "$run_math" "$no_licence_kernel" "$exit3_script" > /dev/null 2>&1
status=$?
[ $status -eq 0 ] || fail "no licence twice: exit status $status, expected 0"
[ "$(cat "$tmpdir/tries")" = 3 ] || fail "no licence twice: $(cat "$tmpdir/tries") tries, expected 3"

rm -f "$tmpdir/tries"
RUN_MATHEMATICA_TRIES=2 sh "$run_math" "$no_licence_kernel" "$exit3_script" > /dev/null 2>&1
status=$?
[ $status -eq 1 ] || fail "no licence: exit status $status, expected 1 after the last try"

if [ $errors -eq 0 ]; then
    echo "test_run_mathematica.sh: all tests passed"
    exit 0
fi

echo "test_run_mathematica.sh: $errors test(s) failed"
exit 1
