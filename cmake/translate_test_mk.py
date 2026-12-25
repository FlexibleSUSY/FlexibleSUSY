#!/usr/bin/env python3
"""Translate the test registration of test/module.mk into test/tests.cmake.

One fs_test() call per (test, condition set); fs_test() skips tests whose
conditions don't hold and tests already defined.  Usage:
  translate_test_mk.py <FS root>           writes <root>/test/tests.cmake
  translate_test_mk.py <FS root> --check   fails if it is out of date

Run it after registering a test in test/module.mk, as long as both build
systems exist.
"""
import re, sys
from pathlib import Path

root = Path(sys.argv[1])
lines = (root / "test/module.mk").read_text().split("\n")

# join continuation lines, remembering nothing else
joined = []
buf = ""
for l in lines:
    if l.rstrip().endswith("\\"):
        buf += l.rstrip()[:-1] + " "
    else:
        joined.append(buf + l)
        buf = ""

FEATURES = {"META", "COLLIER", "LOOPTOOLS", "FFLITE", "LIBRARYLINK", "GM2CALC",
            "SQLITE", "THREADS", "TSIL", "LILITH", "HIGGSTOOLS", "FEYNARTS",
            "FORMCALC", "SHARED_LIBS", "HIMALAYA"}

def parse_cond(line):
    """Return a list of condition tokens, or None for conditions to ignore."""
    m = re.match(r"\s*(ifeq|ifneq)\s*\((.*)\)\s*$", line)
    if not m:
        raise ValueError(line)
    kind, body = m.groups()
    if "MAKECMDGOALS" in body:
        return None
    m2 = re.match(r"\$\(findstring (\w+),\$\(SOLVERS\)\),\s*$", body)
    if m2 and kind == "ifneq":
        return ["SOLVER:" + m2.group(1)]
    if body.replace(" ", "") == "$(OPERATING_SYSTEM),Darwin" and kind == "ifneq":
        return ["NOT_APPLE"]
    m2 = re.match(r"\$\(FLEXIBLESUSY_LOOP_LIBRARY\),\s*(\d)$", body)
    if m2 and kind == "ifeq":
        return ["LOOPLIB:" + m2.group(1)]
    lhs, rhs = body.split(",")
    if kind != "ifeq" or set(rhs.split()) != {"yes"} or len(rhs.split()) != len(lhs.split()):
        raise ValueError(line)
    toks = []
    for v in lhs.split():
        v = v.strip("$()")
        if v == "WITH_SOFTSUSY":        # test/SOFTSUSY is always built
            continue
        if v.startswith("WITH_"):
            toks.append("MODEL:" + v[5:])
        elif v.startswith("FLEXIBLEDECAY_"):
            toks.append("DECAYS:" + v[14:])
        elif v == "TEST_META_SRC_ENABLED":
            toks.append("FEATURE:META")
        elif v.startswith("ENABLE_") and v[7:] in FEATURES:
            toks.append("FEATURE:" + v[7:])
        else:
            raise ValueError(line)
    return toks

stack = []       # list of token lists (None = ignored condition)
entries = []     # (name, kind, tokens)
reg_end = next(i for i, l in enumerate(joined) if l.startswith("TEST_OBJ :="))
uv_models = []
for l in joined[:reg_end]:
    s = l.strip()
    if s.startswith(("ifeq", "ifneq")):
        stack.append(parse_cond(s)); continue
    if s.startswith("endif"):
        stack.pop(); continue
    if s.startswith("else"):
        stack[-1] = ["ELSE"]; continue
    m = re.match(r"UV_FINITENESS_MODELS\s*:=\s*(.*)", s)
    if m:
        uv_models = m.group(1).split(); continue
    m = re.match(r"(TEST_SRC|TEST_SH|TEST_META)\s*[:+]?=\s*(.*)", s)
    if not m:
        continue
    var, rest = m.groups()
    if any(c is None for c in stack):
        continue
    toks = [t for c in stack for t in c]
    if "ELSE" in toks:
        raise ValueError("test registered in an else branch: " + l)
    if "UV_FINITENESS_MODELS" in rest:
        for M in uv_models:
            entries.append((f"test_{M}_uv_finiteness.cpp", var, toks + ["MODEL:" + M]))
        continue
    for f in re.findall(r"\$\(DIR\)/(\S+)", rest):
        entries.append((f, var, toks))

# link rules: test_X.x: $(LIBM) ...   and per-test CPPFLAGS
libs, defs = {}, {}
for l in joined:
    m = re.match(r"((?:\$\(DIR\)/test_\w+\.x\s*)+):\s*(.*)$", l.strip())
    if not m:
        continue
    targets = re.findall(r"test_(\w+)\.x", m.group(1))
    rhs = m.group(2)
    if rhs.startswith("CPPFLAGS"):
        for t in targets:
            defs.setdefault(t, []).extend(re.findall(r"-D(\S+)", rhs))
        continue
    models = [x for x in re.findall(r"\$\(LIB(\w+)\)", rhs)
              if x not in ("SOFTSUSY", "TEST", "FLEXI", "PV", "FFLITE")]
    for t in targets:
        libs.setdefault(t, [])
        libs[t] += [x for x in models if x not in libs[t]]
for M in uv_models:
    libs.setdefault(f"{M}_uv_finiteness", []).append(M)

def cmake_quote(d):
    return '"' + d.replace("\\", "\\\\").replace('"', '\\"') + '"'

out = ["# Generated from test/module.mk by cmake/translate_test_mk.py; see test/CMakeLists.txt.",
       "# fs_test(<file> [MODELS ...] [DECAYS ...] [FEATURES ...] [SOLVERS ...]",
       "#         [LOOP_LIBRARY n] [NOT_APPLE] [LIBRARIES <model> ...] [DEFINITIONS ...])", ""]
seen = set()
for f, var, toks in entries:
    key = (f, tuple(sorted(set(toks))))
    if key in seen:
        continue
    seen.add(key)
    args = [f]
    groups = {}
    for t in toks:
        k, _, v = t.partition(":")
        groups.setdefault(k, [])
        if v and v not in groups[k]:
            groups[k].append(v)
    for k, kw in (("MODEL", "MODELS"), ("DECAYS", "DECAYS"), ("FEATURE", "FEATURES"),
                  ("SOLVER", "SOLVERS"), ("LOOPLIB", "LOOP_LIBRARY")):
        if groups.get(k):
            args += [kw] + groups[k]
    if "NOT_APPLE" in groups:
        args.append("NOT_APPLE")
    stem = f.rsplit(".", 1)[0].removeprefix("test_")
    if f.endswith(".cpp"):
        if libs.get(stem):
            args += ["LIBRARIES"] + libs[stem]
        if defs.get(stem):
            args += ["DEFINITIONS"] + [cmake_quote(d) for d in defs[stem]]
    out.append("fs_test(" + " ".join(args) + ")")
text = "\n".join(out) + "\n"
target = root / "test/tests.cmake"
if "--check" in sys.argv[2:]:
    if not target.exists() or target.read_text() != text:
        sys.exit("test/tests.cmake is out of date: run cmake/translate_test_mk.py " + str(root))
    sys.exit(0)
target.write_text(text)
print(len(out) - 4, "fs_test calls,", len({e[0] for e in entries}), "tests")
