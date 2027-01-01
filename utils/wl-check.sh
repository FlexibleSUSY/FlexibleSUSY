#!/bin/bash
# Check changed Wolfram Language files with CodeInspector, reporting only findings
# on changed lines.
#
# Usage: wl-check.sh [-a] [-c <confidence>] [<base>] [-- <file>...]
#   <base>  commit to compare with (default: merge-base with origin/development)
#   -a      report findings on all lines, not only changed ones
#   -c      minimum confidence (default 0.9)
# Files default to the .m/.wl/.wlt files changed relative to <base> (including
# uncommitted and untracked ones). Untracked files are checked completely.
# Reports Fatal and Error findings with confidence >= threshold. Exit code 1 if any.
# Files that CodeInspector refuses (e.g. too large, such as meta/MSSM/das2.m) are listed as
# NOT CHECKED; exit code 2 if there are any and no findings.
# Also reports symbols written in the SARAH` context that SARAH defines in
# Susyno`LieGroups` (e.g. SARAH`conj, SARAH`i1): such a name creates a new symbol
# that shadows SARAH's, so patterns with it silently match nothing.
#
# Run it from a FlexibleSUSY checkout, e.g. before committing changes to meta/*.m
# or test/*.m.  Needs the Wolfram Engine or Mathematica (12.0 or later, with
# CodeInspector).  The kernel is started with $WL_CHECK_KERNEL (default: wolfram,
# else math).  It takes one kernel licence for a few seconds; the script refuses
# to run if $WL_CHECK_MAX_KERNELS (default 2, the limit of common licences) main
# kernels are already running.

set -u
all=0
conf=0.9
base=""
files=()
while [ $# -gt 0 ]; do
   case "$1" in
      -a) all=1 ;;
      -c) conf="$2"; shift ;;
      --) shift; files=("$@"); break ;;
      *) base="$1" ;;
   esac
   shift
done

root=$(git rev-parse --show-toplevel) || exit 2
cd "$root" || exit 2
[ -n "$base" ] || base=$(git merge-base origin/development HEAD 2>/dev/null) || base=HEAD

if [ ${#files[@]} -eq 0 ]; then
   # no mapfile: macOS has bash 3.2
   while IFS= read -r f; do files+=("$f"); done < <(
      { git diff --name-only "$base" -- '*.m' '*.wl' '*.wlt';
        git ls-files --others --exclude-standard -- '*.m' '*.wl' '*.wlt'; } | sort -u)
fi
[ ${#files[@]} -gt 0 ] || { echo "wl-check: no Wolfram Language files changed relative to $base"; exit 0; }

kernel=${WL_CHECK_KERNEL:-}
if [ -z "$kernel" ]; then
   if command -v wolfram >/dev/null 2>&1; then kernel=wolfram; else kernel=math; fi
fi
command -v "$kernel" >/dev/null 2>&1 || { echo "wl-check: $kernel not found (set WL_CHECK_KERNEL)" >&2; exit 2; }

max_kernels=${WL_CHECK_MAX_KERNELS:-2}
if [ "$(sh utils/count-main-kernels.sh)" -ge "$max_kernels" ]; then
   echo "wl-check: $max_kernels Wolfram kernels already running, not starting another (WL_CHECK_MAX_KERNELS)" >&2
   exit 2
fi

ranges=$(mktemp)
trap 'rm -f "$ranges"' EXIT
for f in "${files[@]}"; do
   [ -f "$f" ] || continue
   if [ $all -eq 1 ] || ! git ls-files --error-unmatch -- "$f" >/dev/null 2>&1; then
      printf '%s\t1\t1000000000\n' "$f" >> "$ranges"
   else
      git diff -U0 "$base" -- "$f" | sed -n -E 's/^@@ -[0-9,]* \+([0-9]+)(,([0-9]+))? @@.*/\1 \3/p' |
         while read -r start count; do
            count=${count:-1}
            [ "$count" -eq 0 ] && continue
            printf '%s\t%d\t%d\n' "$f" "$start" $((start + count - 1)) >> "$ranges"
         done
   fi
done
[ -s "$ranges" ] || { echo "wl-check: nothing to check"; exit 0; }

# Symbols of SARAH's Lie group package (context Susyno`LieGroups`, which has no
# twin in SARAH`), from SARAH 4.15.5:
#   Select[Names["Susyno`LieGroups`*"], !StringContainsQ[#, "$"]&]
susyno='a|adjoint|Adjoint|b|b1|b2|b3|begin|c|cas|Casimir|col|CongruencyClass|conj|ConjugateIrrep|Conjugations|delta|dim|dim1|dim2|DimR|dims|down|dt|DynkinIndex|e|E6|el|end|ex|expr|f|f4|g2|group|groups|i|i1|index|input|Invariants|InvariantsBaseMethod|j|j1|j2|j3|k|l1|m|M|m2|matrix|max|n|n2|name|pos|r|r1|r2|ReduceRepProduct|rep|RepMatrices|reps|repsWithSizeN|res|res1|res2|result|s|sR|SU3|TriangularAnomalyValue|up|v|v1|v2|var1|var2|var3|vector|w|weight|weights|x|x1|x2|x3|y|y1'
context_re='SARAH`('"$susyno"')([^A-Za-z0-9$`]|$)'
context_findings=$(cut -f1 "$ranges" | sort -u | while read -r f; do
   awk -v f="$f" -v re="$context_re" -F '\t' '
      FNR == NR { if ($1 == f) { lo[++nr] = $2; hi[nr] = $3 } next }
      {
         for (i = 1; i <= nr; i++) if (lo[i] <= FNR && FNR <= hi[i]) break
         if (i > nr) next
         rest = $0; col = 0
         while (match(rest, re)) {
            sym = substr(rest, RSTART + 6, RLENGTH - 6); sub(/[^A-Za-z0-9]$/, "", sym)
            printf "%s:%d:%d: Error SARAHContext: SARAH`%s lives in Susyno`LieGroups`; write %s or Susyno`LieGroups`%s\n",
                   f, FNR, col + RSTART, sym, sym, sym
            col += RSTART + 5 + length(sym); rest = substr(rest, RSTART + 6 + length(sym))
         }
      }' "$ranges" "$f"
done)
[ -n "$context_findings" ] && printf '%s\n' "$context_findings"
n_context=$(printf '%s' "$context_findings" | grep -c . )

RANGES="$ranges" CONF="$conf" "$kernel" -noprompt -run '
Needs["CodeInspector`"];
rows = StringSplit[#, "\t"]& /@ Select[ReadList[Environment["RANGES"], String], # =!= ""&];
byFile = GroupBy[rows, First -> ({ToExpression[#[[2]]], ToExpression[#[[3]]]}&)];
minConf = ToExpression[Environment["CONF"]];
n = 0;
notChecked = 0;
KeyValueMap[Function[{f, rs},
   Module[{lints = CodeInspector`CodeInspect[File[f]]},
      (* CodeInspect returns a Failure for files it cannot check, e.g.
         Failure["FileTooLarge", ...] *)
      If[!ListQ[lints],
         notChecked++;
         WriteString["stdout", f, ": NOT CHECKED: CodeInspect returned ",
            If[Head[lints] === Failure, First[lints], Head[lints]], "\n"];
         Return[Null, Module]];
      Scan[Function[l,
         Module[{tag = l[[1]], desc = l[[2]], sev = l[[3]], data = l[[4]], line, col, endLine},
            {line, col} = data[CodeParser`Source][[1]];
            endLine = data[CodeParser`Source][[2, 1]];
            (* Fatal findings (syntax errors) are reported anywhere in the file:
               e.g. an unmatched bracket is reported at its opening line, which
               may be unchanged when the closing one was removed *)
            If[MemberQ[{"Fatal", "Error"}, sev] &&
               (sev === "Fatal" || TrueQ[data[ConfidenceLevel] >= minConf]) &&
               (sev === "Fatal" || AnyTrue[rs, #[[1]] <= endLine && line <= #[[2]]&]),
               n++;
               WriteString["stdout", f, ":", line, ":", col, ": ", sev, " ", tag,
                  " (", data[ConfidenceLevel], "): ",
                  StringReplace[ToString[desc], "``" -> "`"], "\n"]]]],
         lints]]], byFile];
WriteString["stdout", "wl-check: ", n, " finding(s) in ", Length[byFile] - notChecked, " file(s)",
   If[notChecked > 0, ", " <> ToString[notChecked] <> " file(s) not checked", ""], "\n"];
Exit[Which[n > 0, 1, notChecked > 0, 2, True, 0]]' 2>&1
status=$?
[ "$n_context" -gt 0 ] && echo "wl-check: $n_context SARAH context finding(s)"
[ "$status" -ne 0 ] && exit "$status"
[ "$n_context" -gt 0 ] && exit 1
exit 0
