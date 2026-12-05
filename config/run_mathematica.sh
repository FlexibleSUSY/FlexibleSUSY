#!/bin/sh

# Runs a Wolfram Language script with a Mathematica kernel that reads
# its input from stdin (math, MathKernel, WolframKernel):
#
#    run_mathematica.sh [--log=<file>] <kernel> <script.m>
#
# If the licence has no free kernel (e.g. with make -j, or while
# another kernel runs), the kernel prints a password error for each
# entry of its password file and quits.  Then this script waits and
# tries again, every ${RUN_MATHEMATICA_WAIT} seconds (default 15), at
# most ${RUN_MATHEMATICA_TRIES} times (default 40, i.e. 10 minutes).
#
# The output of the kernel goes to stdout, or to <file> with --log.  On
# stdout, the output is held back until the kernel has started (its
# first input prompt), so that the password errors of a kernel without
# a licence aren't printed, unless the last try fails.
#
# At most ${RUN_MATHEMATICA_KERNELS} kernels (default:
# ${RUN_MATHEMATICA_MAX_KERNELS}, the number the licence allows, which
# configure stores in the Makefile; empty = no limit) run at once through
# this script, e.g. with make -j and several models.  Each kernel takes
# a slot, a directory in ${RUN_MATHEMATICA_SLOTS_DIR} (default:
# ${TMPDIR:-/tmp}/flexiblesusy-kernel-slots-<user id>, shared by all
# checkouts of the user, as they share the licence).  Further calls wait
# for a free slot without a time limit.  A slot whose process has
# exited (e.g. killed) is taken over.  The kernel can count the slots in
# use to share the subkernels (meta/Utils.m, LaunchSubkernels).
#
# The exit status is that of the kernel, or 1 if it got no licence.

log=""

case "$1" in
    --log=*) log="${1#--log=}"; shift ;;
esac

if [ $# -ne 2 ]; then
    echo "Usage: $0 [--log=<file>] <kernel> <script.m>" >&2
    exit 1
fi

math="$1"
script="$2"
wait_time="${RUN_MATHEMATICA_WAIT:-15}"
max_tries="${RUN_MATHEMATICA_TRIES:-40}"
no_licence="cannot find a valid password"

max_kernels="${RUN_MATHEMATICA_KERNELS:-${RUN_MATHEMATICA_MAX_KERNELS:-}}"
case "$max_kernels" in
    ''|*[!0-9]*|0) max_kernels="" ;;
esac
slots_dir="${RUN_MATHEMATICA_SLOTS_DIR:-${TMPDIR:-/tmp}/flexiblesusy-kernel-slots-$(id -u)}"
export RUN_MATHEMATICA_SLOTS_DIR="$slots_dir"
slot=""

status_file="$(mktemp)" || exit 1
output_file="$(mktemp)" || { rm -f "$status_file"; exit 1; }
trap 'rm -f "$status_file" "$output_file"; release_slot' EXIT
trap 'exit 1' HUP INT TERM

# Takes one of the ${max_kernels} slots (mkdir is atomic), waiting for a
# free one.  The slot stores the PID of this script.
acquire_slot() {
    [ -z "$max_kernels" ] && return 0
    mkdir -p "$slots_dir" || return 0
    waiting=0
    while :; do
        i=1
        while [ $i -le "$max_kernels" ]; do
            if mkdir "$slots_dir/slot$i" 2>/dev/null; then
                echo $$ > "$slots_dir/slot$i/pid"
                slot="$slots_dir/slot$i"
                [ $waiting -eq 1 ] && echo "Got a Mathematica kernel slot for ${script}."
                return 0
            fi
            # a slot without a running process is free (an empty pid
            # file means that its owner is just taking it)
            pid="$(cat "$slots_dir/slot$i/pid" 2>/dev/null)"
            if [ -n "$pid" ] && ! kill -0 "$pid" 2>/dev/null; then
                rm -rf "$slots_dir/slot$i"
                continue
            fi
            i=$((i + 1))
        done
        if [ $waiting -eq 0 ]; then
            echo "Waiting for one of the ${max_kernels} Mathematica kernel slots for ${script} ..."
            waiting=1
        fi
        sleep "$wait_time"
    done
}

release_slot() {
    if [ -n "$slot" ] && [ "$(cat "$slot/pid" 2>/dev/null)" = "$$" ]; then
        rm -rf "$slot"
    fi
    slot=""
}

# Runs the kernel once; returns 75 if it got no licence, otherwise its
# exit status.  $1 = 1 to print the output of a kernel without licence.
run_once() {
    if [ -n "$log" ]; then
        printf "%s" "Get[\"${script}\"]; Quit[]" | "$math" > "$log" 2>&1
        status=$?
        if grep -q "$no_licence" "$log"; then
            return 75
        fi
        return $status
    fi

    # Hold back the output until the first input prompt, which the
    # kernel prints only after it got a licence, then pass the rest on
    # unchanged with cat (also lines that are updated with \r).
    { printf "%s" "Get[\"${script}\"]; Quit[]" | "$math" 2>&1; echo $? > "$status_file"; } | \
        (
            : > "$output_file"
            while IFS= read -r line || [ -n "$line" ]; do
                printf "%s\n" "$line" >> "$output_file"
                case "$line" in
                    *"In[1]:="*) cat "$output_file"; exec cat ;;
                esac
            done
            if grep -q "$no_licence" "$output_file"; then
                [ "$1" = 1 ] && cat "$output_file"
                exit 75
            fi
            cat "$output_file"
        )
    filter_status=$?
    if [ $filter_status -eq 75 ]; then
        return 75
    fi
    status="$(cat "$status_file")"
    return "${status:-1}"
}

acquire_slot

try=1
while :; do
    last=0
    [ $try -ge "$max_tries" ] && last=1
    run_once $last
    status=$?
    [ $status -ne 75 ] && exit $status
    if [ $last -eq 1 ]; then
        echo "Error: no free Mathematica licence for ${script}, gave up after ${try} tries." >&2
        exit 1
    fi
    [ $try -eq 1 ] && echo "No free Mathematica licence for ${script}, waiting ..."
    try=$((try + 1))
    sleep "$wait_time"
done
