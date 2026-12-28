#!/bin/sh

# Tests utils/count-main-kernels.sh with fake pgrep and ps programs, which
# accept only what both the Linux and the BSD/macOS versions understand
# (bug 400: "pgrep -a" prints no arguments on macOS, so subkernels were
# counted as main kernels).  No Wolfram kernel is needed.

BASEDIR=$(cd "$(dirname "$0")" && pwd)
count_cmd="$BASEDIR/../utils/count-main-kernels.sh"
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/test_count_main_kernels.XXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT

mkdir "$tmpdir/bin"

# the file "processes" has one line "<pid> <arguments>" per kernel
cat > "$tmpdir/bin/pgrep" << 'EOT'
#!/bin/sh
[ "$*" = "-x WolframKernel" ] || { echo "pgrep: not portable: $*" >&2; exit 2; }
[ -s "$PROCESSES" ] || exit 1
awk '{ print $1 }' "$PROCESSES"
EOT

# without -ww, BSD ps cuts the lines at 79 columns
cat > "$tmpdir/bin/ps" << 'EOT'
#!/bin/sh
width=79
if [ "$1" = -ww ]; then width=100000; shift; fi
[ "$1 $2 $3" = "-o args= -p" ] && [ $# -eq 4 ] ||
    { echo "ps: not portable: $*" >&2; exit 2; }
awk -v pids=",$4," -v width="$width" '
    index(pids, "," $1 ",") { sub(/^[0-9]+ /, ""); print substr($0, 1, width) }
' "$PROCESSES"
EOT
chmod +x "$tmpdir/bin/pgrep" "$tmpdir/bin/ps"

PROCESSES="$tmpdir/processes"
export PROCESSES

errors=0

# check <expected count> <description>, with the process list on stdin
check() {
    cat > "$PROCESSES"
    result=$(PATH="$tmpdir/bin:$PATH" sh "$count_cmd" 2>&1)
    status=$?
    if [ "$result" = "$1" ] && [ "$status" -eq 0 ]; then
        echo "ok: $2 -> $result"
    else
        echo "FAIL: $2: got \"$result\" (status $status), expected $1"
        errors=$((errors + 1))
    fi
}

kernel="/Applications/Mathematica.app/Contents/MacOS/WolframKernel"
subkernel="$kernel -noinit -wstp -linkmode Connect -linkname 49152@127.0.0.1,49153@127.0.0.1 -subkernel -noinit"

check 0 "no kernel" < /dev/null

check 1 "one main kernel" << EOT
101 $kernel
EOT

check 1 "one main kernel with two subkernels" << EOT
101 $kernel -noprompt
102 $subkernel
103 $subkernel
EOT

check 2 "two main kernels, one with a subkernel" << EOT
101 $kernel
102 $subkernel
1030 $kernel -run Print[1]
EOT

check 0 "only a subkernel" << EOT
102 $subkernel
EOT

if [ "$errors" -eq 0 ]; then
    echo "Test result: OK"
    exit 0
fi

echo "Test result: FAIL ($errors errors)"
exit 1
