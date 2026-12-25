#!/usr/bin/env bash
# Reports what FlexibleSUSY needs and what of it is installed.  It only
# reads: it installs and changes nothing.
#
# Usage: bash check_env.sh [--math-cmd=<kernel>] [--no-math] [--search=<dir>]...
#
#   --math-cmd=<kernel>  Wolfram kernel to check (default: the first of
#                        math, wolfram, WolframKernel found in PATH)
#   --no-math            don't start a Wolfram kernel
#   --search=<dir>       also look for COLLIER, LoopTools, TSIL, Himalaya,
#                        GM2Calc and HiggsTools under <dir> (up to 5 levels;
#                        default: $HOME, /usr/local and /opt, 4 levels)
#
# Each line starts with "ok", "missing", "old", "warn" or "info".

set -u

math_cmd=""
check_math=true
search_dirs=()
for arg in "$@"; do
    case "$arg" in
        --math-cmd=*) math_cmd="${arg#*=}" ;;
        --no-math)    check_math=false ;;
        --search=*)   search_dirs+=("${arg#*=}") ;;
        -h|--help)    sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 1 ;;
    esac
done

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/fs-check-env.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT

report() { printf '%-8s %s\n' "$1" "$2"; }
have() { command -v "$1" > /dev/null 2>&1; }

# version_ge A B: true if version A >= version B (numeric, dot-separated)
version_ge() {
    local IFS=.
    local -a a=($1) b=($2)
    local i
    for i in 0 1 2; do
        local x=${a[i]:-0} y=${b[i]:-0}
        x=${x%%[!0-9]*}; y=${y%%[!0-9]*}
        x=${x:-0}; y=${y:-0}
        if (( 10#$x > 10#$y )); then return 0; fi
        if (( 10#$x < 10#$y )); then return 1; fi
    done
    return 0
}

os=$(uname -s)
brew_prefix=""
if [ "$os" = Darwin ] && have brew; then brew_prefix=$(brew --prefix); fi

echo "== System"
if [ -r /etc/os-release ]; then
    report info "OS: $(. /etc/os-release; echo "${PRETTY_NAME:-$NAME}") ($(uname -m))"
else
    report info "OS: $os $(uname -r) ($(uname -m))"
fi
if have nproc; then cores=$(nproc); else cores=$(sysctl -n hw.ncpu 2> /dev/null || echo "?"); fi
report info "CPU cores: $cores"
if [ -r /proc/meminfo ]; then
    mem_avail=$(awk '/MemAvailable/ {printf "%.1f", $2/1048576}' /proc/meminfo)
    mem_total=$(awk '/MemTotal/ {printf "%.1f", $2/1048576}' /proc/meminfo)
    swap_free=$(awk '/SwapFree/ {printf "%.1f", $2/1048576}' /proc/meminfo)
    report info "memory: ${mem_avail} GB available of ${mem_total} GB, ${swap_free} GB swap free"
    if awk -v m="$mem_total" 'BEGIN { exit !(m < 8) }'; then
        report warn "less than 8 GB of RAM: compile with make -j1 or -j2 and start with small models (SM, MSSM)"
    fi
elif [ "$os" = Darwin ]; then
    report info "memory: $(( $(sysctl -n hw.memsize) / 1073741824 )) GB"
fi
disk_free=$(df -Pk . | awk 'NR == 2 {printf "%.0f", $4/1048576}')
report info "free disk space here: ${disk_free} GB"
if [ "${disk_free:-0}" -lt 10 ]; then
    report warn "less than 10 GB free: one model needs 0.5-5 GB once compiled"
fi

echo "== Build tools"
for t in make cmake wget curl tar; do
    if have "$t"; then report ok "$t"; else report missing "$t"; fi
done
if have gfortran; then
    report ok "gfortran $(gfortran -dumpfullversion -dumpversion 2> /dev/null)"
else
    report missing "gfortran (Fortran compiler; needed for COLLIER, LoopTools and the Fortran parts of FlexibleSUSY)"
fi

echo "== C++ compilers (C++20 with <concepts>, <span>, <numbers>)"
cat > "$tmpdir/cxx20.cpp" << 'EOF'
#include <concepts>
#include <numbers>
#include <span>
template <std::floating_point T> T f(std::span<const T> s) { return s[0] * std::numbers::pi_v<T>; }
int main() { double a[1] = {1.0}; return f<double>(a) > 3 ? 0 : 1; }
EOF
good_cxx=""
for cxx in g++ clang++ g++-14 g++-13 g++-12 g++-11 g++-10 g++-9 g++-8 clang++-18 clang++-17 clang++-16 clang++-15 clang++-14 clang++-13 clang++-12 clang++-11 clang++-10 icpx; do
    have "$cxx" || continue
    # skip versioned names that are the same program as an unversioned one
    real=$(command -v "$cxx")
    real=$(readlink -f "$real" 2> /dev/null || echo "$real")
    case " ${seen_cxx:-} " in *" $real "*) continue ;; esac
    seen_cxx="${seen_cxx:-} $real"
    ver=$("$cxx" --version 2> /dev/null | head -n 1)
    if "$cxx" -std=c++20 -o "$tmpdir/cxx20" "$tmpdir/cxx20.cpp" > "$tmpdir/cxx20.log" 2>&1; then
        report ok "$cxx: $ver"
        [ -z "$good_cxx" ] && good_cxx="$cxx"
    else
        report old "$cxx: $ver (fails the C++20 test; needs g++ >= 10.1, or clang++ >= 10 with libstdc++ >= 10)"
    fi
done
if [ -z "${seen_cxx:-}" ]; then
    report missing "C++ compiler (g++ >= 10.1 or clang++ >= 10)"
elif [ -z "$good_cxx" ]; then
    report missing "a C++20 compiler: install g++ >= 10 (e.g. the g++-10 package on Ubuntu 20.04)"
fi

echo "== Libraries"
inc_flags=()
for d in /usr/include/eigen3 /usr/local/include/eigen3 /opt/homebrew/include/eigen3 /opt/homebrew/include /usr/local/include; do
    [ -d "$d" ] && inc_flags+=("-I$d")
done
[ -n "${CONDA_PREFIX:-}" ] && inc_flags+=("-I$CONDA_PREFIX/include" "-I$CONDA_PREFIX/include/eigen3")
probe() { # probe <header> <expression printing a version>
    local cxx=${good_cxx:-c++}
    printf '#include <%s>\n#include <cstdio>\nint main() { %s; }\n' "$1" "$2" > "$tmpdir/probe.cpp"
    # ${a[@]+"${a[@]}"}: with set -u, bash < 4.4 fails on an empty array
    "$cxx" -std=c++20 ${inc_flags[@]+"${inc_flags[@]}"} -o "$tmpdir/probe" "$tmpdir/probe.cpp" > /dev/null 2>&1 &&
        "$tmpdir/probe"
}
if v=$(probe boost/version.hpp 'std::printf("%d.%d.%d", BOOST_VERSION / 100000, BOOST_VERSION / 100 % 1000, BOOST_VERSION % 100)'); then
    if ! version_ge "$v" 1.62.0; then
        report old "Boost $v (needs >= 1.62.0)"
    elif [ "${v%.*}" = 1.64 ]; then
        report old "Boost $v (1.64 is not supported: its odeint doesn't compile)"
    else
        report ok "Boost $v (headers)"
    fi
else
    report missing "Boost headers (>= 1.62, not 1.64)"
fi
boost_test=""
for d in /usr/lib /usr/lib64 /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu /usr/local/lib /opt/homebrew/lib ${CONDA_PREFIX:+$CONDA_PREFIX/lib}; do
    for f in "$d"/libboost_unit_test_framework*; do
        [ -e "$f" ] && { boost_test="$d"; break 2; }
    done
done
if [ -n "$boost_test" ]; then
    report ok "Boost.Test library in $boost_test (only for the tests)"
else
    report info "Boost.Test library not found in the usual places (only needed for the tests; e.g. libboost-test-dev)"
fi
# configure up to 2.9.x searches /usr/lib/<arch>-linux-gnu only when both tools exist;
# later versions read /etc/os-release (#1106). Without a configure here, assume an old release.
if [ -r /etc/os-release ] && grep -q -i -E '^(ID|ID_LIKE)=.*(debian|ubuntu)' /etc/os-release \
    && ! { [ -r configure ] && grep -q 'os-release' configure; }; then
    if ! have lsb_release || ! have dpkg-architecture; then
        report warn "lsb_release or dpkg-architecture missing (packages lsb-release, dpkg-dev): configure of FlexibleSUSY <= 2.9.x won't find libraries in /usr/lib/$(uname -m)-linux-gnu; install them or pass --with-boost-libdir=/usr/lib/$(uname -m)-linux-gnu"
    fi
fi
if [ ! -d test ] && [ -x configure ]; then
    report info "no test/ directory (release tarball): --with-optional-modules=test needs a git clone"
fi
if v=$(probe sqlite3.h 'std::printf("%s", SQLITE_VERSION)'); then
    report ok "SQLite $v (optional: database output)"
else
    report info "SQLite headers not found (optional: database output; libsqlite3-dev or sqlite-devel)"
fi
# Eigen >= 5 defines EIGEN_VERSION_STRING (its EIGEN_WORLD/MAJOR/MINOR_VERSION read 3.5.0)
if v=$(probe Eigen/Core '
#ifdef EIGEN_VERSION_STRING
    std::printf("%s", EIGEN_VERSION_STRING)
#else
    std::printf("%d.%d.%d", EIGEN_WORLD_VERSION, EIGEN_MAJOR_VERSION, EIGEN_MINOR_VERSION)
#endif
'); then
    if version_ge "$v" 3.3.0; then report ok "Eigen $v"; else report old "Eigen $v (needs >= 3.3)"; fi
else
    report missing "Eigen 3 headers (>= 3.3)"
fi
if have gsl-config; then
    v=$(gsl-config --version)
    if version_ge "$v" 2.0; then report ok "GSL $v"; else report old "GSL $v (needs >= 2.0)"; fi
else
    report missing "GSL >= 2.0 (gsl-config not found)"
fi
if have python3; then
    py_inc=$(python3 -c 'import sysconfig; print(sysconfig.get_paths()["include"])' 2> /dev/null)
    if [ -n "$py_inc" ] && [ -r "$py_inc/Python.h" ]; then
        report ok "Python $(python3 -c 'import platform; print(platform.python_version())') development files (only for Lilith)"
    else
        report info "Python 3 development files not found (only for Lilith; e.g. python3-dev or python3-devel)"
    fi
fi
if have conan; then report info "Conan: $(conan --version 2> /dev/null)"; fi
for f in conanbuild.sh conanrun.sh; do
    [ -e "$f" ] && report info "$f exists here: libraries were installed with Conan (source conanrun.sh before running tests)"
done

echo "== Optional libraries (found by file name; configure checks them properly)"
if [ ${#search_dirs[@]} -eq 0 ]; then
    search_dirs=("$HOME" /usr/local /opt)
    depth=4
else
    depth=5
fi
find_lib() { # find_lib <label> <pattern>...
    local label=$1; shift
    local -a expr=()
    local p
    for p in "$@"; do expr+=(-o -name "$p"); done
    local hits
    # Copies in lib, lib64, ... first: COLLIER's CMake also writes libcollier.a to the top of its
    # source directory.  Copies elsewhere are still listed (TSIL is used from its source directory).
    hits=$(find "${search_dirs[@]}" -maxdepth "$depth" \( -path '*/.cache' -o -path '*/.local/share/Trash' \) -prune \
              -o \( "${expr[@]:1}" \) -print 2> /dev/null \
           | awk '{ b = $0; sub(/.*\//, "", b); d = $0; sub(/\/[^\/]*$/, "", d); sub(/.*\//, "", d)
                    print (b !~ /^lib/ || d ~ /^lib/ ? 0 : 1), $0 }' \
           | sort -s -n -k1,1 | cut -d' ' -f2- | head -n 3)
    if [ -n "$hits" ]; then
        report ok "$label: $(echo "$hits" | tr '\n' ' ')"
    else
        report info "$label: not found"
    fi
}
find_lib "COLLIER (loop library; loop-induced decays)" 'libcollier.a' 'libcollier.so' 'libcollier.dylib'
find_lib "LoopTools (loop library; loop-induced decays)" 'libooptools.a'
find_lib "TSIL (2-loop functions; HSSUSY and others)" 'libtsil.a'
find_lib "Himalaya (3-loop Higgs mass in the MSSM)" 'libHimalaya.a' 'libHimalaya.so' 'libHimalaya.dylib'
find_lib "GM2Calc (MSSM a_mu)" 'libgm2calc.a' 'libgm2calc.so' 'libgm2calc.dylib'
find_lib "HiggsTools (Higgs constraints)" 'libHiggsTools.a' 'libHiggsTools.so' 'libHiggsTools.dylib'
find_lib "Lilith (Higgs signal strengths)" 'lilith' 'Lilith' 'Lilith-2'

echo "== Wolfram kernel and SARAH (needed to generate models)"
if [ -z "$math_cmd" ]; then
    for c in math wolfram WolframKernel; do
        if have "$c"; then math_cmd=$c; break; fi
    done
fi
if ! $check_math; then
    report info "kernel check skipped (--no-math)"
elif [ -z "$math_cmd" ]; then
    report missing "Wolfram kernel (math, wolfram or WolframKernel not in PATH): needed to generate models, not to compile pre-generated ones"
    if have wolframscript; then
        report info "wolframscript exists: the kernel may be installed but not in PATH, or not activated"
    fi
else
    report info "kernel command: $(command -v "$math_cmd" || echo "$math_cmd")"
    running=0
    if have pgrep; then
        running=$(pgrep -x WolframKernel -a 2> /dev/null | grep -vc -- -subkernel)
    fi
    if [ "$running" -ge 2 ]; then
        report warn "$running main kernels are running already: with the common 2-kernel licence a third can't start, so the kernel check is skipped"
    else
        cat > "$tmpdir/check.m" << 'EOF'
(* WriteString, not Print: with -script, Print writes InputForm ("KEY="value) *)
out[k_String, v_] := WriteString["stdout", k, "=", If[StringQ[v], v, ToString[v]], "\n"];
(* CheckAbort: Needs["FormCalc`"] aborts after SARAH, which would end the script *)
load[p_String] := CheckAbort[Quiet[Needs[p]], Null];
fsVersion[v_List] := StringRiffle[ToString /@ v, "."];
fsVersion[v_] := ToString[v];
out["VERSION", First[StringSplit[$Version]]];
out["SYSTEMID", $SystemID];
out["MAXPROC", $MaxLicenseProcesses];
out["MAXSUB", $MaxLicenseSubprocesses];
out["USERBASE", $UserBaseDirectory];
load["SARAH`"];
If[MemberQ[$Packages, "SARAH`"],
   out["SARAH", SA`Version];
   out["SARAHDIR", $sarahDir],
   out["SARAH", "none"]];
load["FeynArts`"];
out["FEYNARTS", If[MemberQ[$Packages, "FeynArts`"], fsVersion[FeynArts`$FeynArts], "none"]];
load["FormCalc`"];
out["FORMCALC", If[MemberQ[$Packages, "FormCalc`"], fsVersion[FormCalc`$FormCalc], "none"]];
Quit[0];
EOF
        timeout_cmd=()
        if have timeout; then timeout_cmd=(timeout -k 10 300); elif have gtimeout; then timeout_cmd=(gtimeout -k 10 300); fi
        ${timeout_cmd[@]+"${timeout_cmd[@]}"} "$math_cmd" -noprompt -script "$tmpdir/check.m" < /dev/null > "$tmpdir/math.log" 2>&1
        status=$?
        get() { sed -n "s/^$1=//p" "$tmpdir/math.log" | head -n 1 | tr -d '\r'; }
        mver=$(get VERSION)
        if [ -z "$mver" ]; then
            if [ "$status" = 124 ]; then
                report warn "the kernel didn't finish within 300 s"
            elif grep -q -i -E 'password|licen|activat' "$tmpdir/math.log"; then
                report missing "a licence for the kernel: it isn't activated, or all licensed kernels are in use (exit status $status)"
            else
                report missing "a working kernel: $math_cmd exited with status $status"
            fi
            report info "kernel output (first lines):"
            head -n 8 "$tmpdir/math.log" | sed 's/^/         | /'
        else
            if version_ge "$mver" 11.0; then
                report ok "Wolfram kernel $mver ($(get SYSTEMID))"
            else
                report old "Wolfram kernel $mver (needs >= 11.0)"
            fi
            report info "licence: $(get MAXPROC) main kernels, $(get MAXSUB) subkernels; settings in $(get USERBASE)"
            sver=$(get SARAH)
            if [ "$sver" = none ] || [ -z "$sver" ]; then
                report missing "SARAH (Needs[\"SARAH\`\"] fails): run ./install-sarah"
            elif version_ge "$sver" 4.11.0; then
                report ok "SARAH $sver in $(get SARAHDIR)"
            else
                report old "SARAH $sver (needs >= 4.11.0)"
            fi
            fa=$(get FEYNARTS); fc=$(get FORMCALC)
            if [ -z "$fa" ]; then
                report warn "FeynArts: unknown, the kernel check stopped before it"
            elif [ "$fa" = none ]; then
                report info "FeynArts not loadable (optional: NPointFunctions observables such as l -> 3l', mu -> e conversion)"
            else
                report ok "FeynArts $fa"
            fi
            if [ -z "$fc" ]; then
                report warn "FormCalc: unknown, the kernel check stopped before it"
            elif [ "$fc" = none ]; then
                report info "FormCalc not loadable (optional, together with FeynArts)"
            else
                report ok "FormCalc $fc"
            fi
            if [ -z "$fa" ] || [ -z "$fc" ]; then
                report info "kernel output (last lines):"
                tail -n 8 "$tmpdir/math.log" | sed 's/^/         | /'
            fi
        fi
    fi
fi

echo "== Summary"
if [ -n "$good_cxx" ]; then report info "suggested compiler: --with-cxx=$good_cxx"; fi
if [ -n "$brew_prefix" ]; then
    report info "Homebrew prefix $brew_prefix: pass the library directories to configure (see README.rst)"
fi
