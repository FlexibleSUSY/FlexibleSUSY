#!/bin/bash
# Run clang-tidy with the checkout's .clang-tidy on C++ files changed relative to a
# base commit, reporting only diagnostics on changed lines.
#
# Usage: tidy-check.sh [-j N] [<base>]
#   <base>  commit to compare with (default: merge-base with origin/development)
# Includes uncommitted changes. Skips templates (*.in) and generated model code.
# Needs the checkout to be configured (config/config.h); include paths are those of a
# FlexibleSUSY build. Exit code 1 if there are diagnostics, 2 if the check failed.
# Needs clang-tidy and clang-tidy-diff (clang-tidy-diff.py in some distributions,
# set CLANG_TIDY_DIFF).

set -u
jobs=8
base=""
while [ $# -gt 0 ]; do
   case "$1" in
      -j) jobs="$2"; shift ;;
      *) base="$1" ;;
   esac
   shift
done

root=$(git rev-parse --show-toplevel) || exit 2
cd "$root" || exit 2
[ -f .clang-tidy ] || { echo "tidy-check: no .clang-tidy in $root" >&2; exit 2; }
[ -n "$base" ] || base=$(git merge-base origin/development HEAD 2>/dev/null) || base=HEAD
git rev-parse -q --verify "$base^{commit}" >/dev/null || { echo "tidy-check: unknown commit $base" >&2; exit 2; }

# include paths of a FlexibleSUSY build: module directories plus the -I paths of the
# external libraries from the configured Makefile
# (-x c++ before the file name, so that headers are checked as C++)
args=(-extra-arg-before=-xc++ -extra-arg=-std=c++20 -extra-arg=-I. -extra-arg=-Iconfig
      -extra-arg=-Isrc -extra-arg=-Itest)
for d in src/* models/* model_specific/*; do
   [ -d "$d" ] && args+=("-extra-arg=-I$d")
done
if [ -f Makefile ]; then
   for inc in $(grep -E '^[A-Z_]+FLAGS +:=' Makefile | grep -oE -- '-I/[^ ]+' | sort -u); do
      args+=("-extra-arg=$inc")
   done
   # configure --disable-compile leaves EIGENFLAGS empty
   grep -qE '^EIGENFLAGS +:= *-I' Makefile || args+=(-extra-arg=-I/usr/include/eigen3)
else
   args+=(-extra-arg=-I/usr/include/eigen3)
fi

tidy_diff=${CLANG_TIDY_DIFF:-}
if [ -z "$tidy_diff" ]; then
   for c in clang-tidy-diff clang-tidy-diff.py; do
      command -v "$c" >/dev/null 2>&1 && { tidy_diff=$c; break; }
   done
fi
[ -n "$tidy_diff" ] || { echo "tidy-check: clang-tidy-diff not found (set CLANG_TIDY_DIFF)" >&2; exit 2; }

# files listed in .clang-format-ignore (e.g. Fortran in a .cpp file) aren't C++
excludes=()
if [ -f .clang-format-ignore ]; then
   while IFS= read -r pattern; do
      case "$pattern" in ''|'#'*) continue ;; esac
      excludes+=(":(exclude,glob)$pattern")
   done < .clang-format-ignore
fi
# ${a[@]+"${a[@]}"}: with set -u, bash < 4.4 fails on an empty array
diff=$(git diff -U0 "$base" -- '*.cpp' '*.hpp' '*.h' ':!templates/*' ':!models/*' ${excludes[@]+"${excludes[@]}"})
if [ -z "$diff" ]; then
   echo "tidy-check: no C++ changes relative to $base"
   exit 0
fi

out=$(printf '%s\n' "$diff" | "$tidy_diff" -p1 -quiet -j "$jobs" "${args[@]}" 2>&1)
status=$?
out=$(printf '%s\n' "$out" |
      grep -v -E '^[0-9]+ warnings? (and [0-9]+ errors? )?generated|^Suppressed [0-9]+ warnings|^Use -header-filter|^No relevant changes found' |
      grep -v -E '^Error while trying to load a compilation database|^Could not auto-detect compilation database|^No compilation database found|^fixed-compilation-database:|^json-compilation-database:|^Running without flags')
if printf '%s\n' "$out" | grep -qE ': (warning|error):'; then
   printf '%s\n' "$out"
   echo "tidy-check: $(printf '%s\n' "$out" | grep -cE ': (warning|error):') diagnostic(s) on changed lines"
   exit 1
fi
if [ "$status" -ne 0 ]; then
   printf '%s\n' "$out"
   echo "tidy-check: $tidy_diff failed with exit status $status, nothing was checked" >&2
   exit 2
fi
echo "tidy-check: no diagnostics on changed lines"
