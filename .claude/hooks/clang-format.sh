#!/bin/bash
# Claude Code PostToolUse hook (registered in .claude/settings.json): formats C++
# files that Claude edited with the checkout's .clang-format.
# - Tracked files: only the lines changed relative to HEAD (git clang-format),
#   so unrelated, unformatted code is left alone.
# - New (untracked) files: the whole file (clang-format -i).
# - Templates (*.in, templates/) are skipped: clang-format breaks @placeholders@.
# - Generated model code (models/<M>/) is skipped.
# Does nothing if jq or clang-format isn't installed, and never fails the edit.

command -v jq >/dev/null 2>&1 && command -v clang-format >/dev/null 2>&1 || exit 0

f=$(jq -r '.tool_response.filePath // .tool_input.file_path // empty')
[ -n "$f" ] && [ -f "$f" ] || exit 0

case "$f" in
   *.cpp|*.hpp|*.h|*.cc|*.inc) ;;
   *) exit 0 ;;
esac

dir=$(dirname "$f")
root=$(git -C "$dir" rev-parse --show-toplevel 2>/dev/null) || exit 0
[ -f "$root/.clang-format" ] && [ -f "$root/meta/FlexibleSUSY.m" ] || exit 0

rel=${f#"$root"/}
case "$rel" in
   templates/*|models/*) exit 0 ;;
esac

cd "$root" || exit 0
if git ls-files --error-unmatch -- "$rel" >/dev/null 2>&1; then
   # git clang-format refuses to modify files with unstaged changes, so take its
   # diff (changed lines vs HEAD only) and apply it to the working tree.
   patch=$(git clang-format --diff -- "$rel" 2>/dev/null)
   case "$patch" in
      "diff --git"*) printf '%s\n' "$patch" | git apply - 2>/dev/null ;;
   esac
else
   clang-format -style=file -i "$rel" 2>/dev/null
fi
exit 0
