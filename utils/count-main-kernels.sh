#!/bin/sh
# Prints the number of running Wolfram main kernels, without the parallel
# subkernels, which a licence counts separately.  Prints 0 if pgrep isn't
# installed.
#
# Usage: count-main-kernels.sh

# Only "pgrep -x" is portable: -a prints the arguments on Linux, but on
# macOS and the BSDs it means "include ancestors" and prints PIDs only.
pids=$(pgrep -x WolframKernel 2> /dev/null | paste -s -d , -)

if [ -z "$pids" ]; then
    echo 0
    exit 0
fi

# -ww: BSD ps cuts the arguments at 79 columns otherwise
ps -ww -o args= -p "$pids" | grep -vc -- -subkernel

# grep's exit status is 1 if it counted 0
exit 0
