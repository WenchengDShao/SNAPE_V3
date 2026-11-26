"""The driver the tools/mutate_*.py scripts of 2026-11-18 share (mutate_cloud.py and
mutate_radiation.py, a day older, carry their own copy of it).

A script hands `run` a test (its sources, its compile flags, its arguments) and a list of
deliberate errors. Each error is a dict:

    name   a short name, for --only and --allow-missed
    what   what is wrong with the code after the change, in words
    file   the source it is made in, relative to the tree ("src/initialize.c")
    old    a piece of that file's text, which must occur in it exactly once
    new    what to put in its place

For every error the driver writes a copy of that one file with that single change into a
temporary directory, compiles the test with the copy in place of the file and runs it. The test
must fail: by failing a check, or by ending for another reason (the driver says which). An error
the test lets through is printed as MISSED and the script exits with status 1. Nothing in the
tree is written; the test's own temporary files go under the same temporary directory.

An entry whose text is no longer found exactly once is an error of the list, not of the model:
it is reported as not applicable and the script exits with status 1 too, so the lists cannot rot
silently when the sources change.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile


def call(cmd, cwd, timeout):
    try:
        r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
        return r.returncode, r.stdout.decode(errors="replace")
    except subprocess.TimeoutExpired as e:
        return 124, (e.stdout or b"").decode(errors="replace") + "\n[timed out]"


def run(doc, test, sources, mutants, flags=(), libs=("-lm",), args=(), prepare=None, timeout=300):
    """test: the name of the test binary; sources: the files of its compile line, relative to the
    tree; args: its arguments (relative paths are relative to the tree); prepare(tree, cc): an
    optional step before the first build (returns extra arguments for the test, or None)."""
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", default=os.path.dirname(here), help="the directory with src/, tools/, input/, config.ini")
    ap.add_argument("--only", default="", help="comma-separated names of the errors to try")
    ap.add_argument("--allow-missed", default="", help="comma-separated errors that may pass the test")
    ap.add_argument("--keep", action="store_true", help="keep the temporary directory (changed sources, outputs)")
    ap.add_argument("--cc", default="gcc")
    a = ap.parse_args()
    tree = os.path.abspath(a.tree)
    only = [x for x in a.only.split(",") if x]
    allowed = [x for x in a.allow_missed.split(",") if x]
    names = [m["name"] for m in mutants]
    assert len(set(names)) == len(names), "duplicate names: %s" % sorted(n for n in names if names.count(n) > 1)
    for x in only + allowed:
        if x not in names:
            sys.exit("no deliberate error named '%s'" % x)
    for m in mutants:
        assert m["file"] in sources, "%s: %s is not a source of the test" % (m["name"], m["file"])

    tmp = tempfile.mkdtemp(prefix="mutate_%s_" % test)
    os.makedirs(os.path.join(tmp, "tmp"))
    os.environ["TMPDIR"] = os.path.join(tmp, "tmp")         # the test's own temporary files
    extra = (prepare(tree, a.cc) if prepare else None) or []
    texts = {}

    def text_of(rel):
        if rel not in texts:
            texts[rel] = open(os.path.join(tree, rel)).read()
        return texts[rel]

    def build_and_run(tag, rel=None, changed=None):
        d = os.path.join(tmp, tag)
        os.makedirs(d)
        srcs = []
        for s in sources:
            if s == rel:
                copy = os.path.join(d, os.path.basename(s))
                open(copy, "w").write(changed)
                srcs.append(copy)
            else:
                srcs.append(os.path.join(tree, s))
        exe = os.path.join(d, test)
        rc, out = call([a.cc] + list(flags) + ["-I" + os.path.join(tree, "src"), "-o", exe] + srcs + list(libs), tree, timeout)
        if rc != 0:
            return "does not compile", out
        rc, out = call([exe] + list(args) + list(extra), tree, timeout)
        open(os.path.join(d, "output.txt"), "w").write(out)
        nfail = sum(1 for line in out.splitlines() if line.startswith("FAIL"))
        if rc == 0:
            return "passes", out
        if nfail:
            return "fails (%d checks)" % nfail, out
        return "stops (exit status %d)" % rc, out

    print("tree: %s" % tree)
    res, out = build_and_run("unchanged")
    print("%-22s %s" % ("unchanged", res))
    if res != "passes":
        print(out[-3000:])
        sys.exit("the test does not pass on the unchanged sources; nothing to measure")

    missed, bad, na, caught = [], [], [], 0
    for m in mutants:
        if only and m["name"] not in only:
            continue
        src = text_of(m["file"])
        n = src.count(m["old"])
        if n != 1:
            na.append(m["name"])
            print("%-22s not applicable: its text occurs %d times in this %s" % (m["name"], n, m["file"]))
            continue
        res, out = build_and_run(m["name"], m["file"], src.replace(m["old"], m["new"]))
        if res == "does not compile":
            bad.append(m["name"])
            print("%-22s DOES NOT COMPILE (an error of the list)\n%s" % (m["name"], out[-800:]))
        elif res == "passes":
            missed.append(m["name"])
            print("%-22s MISSED: the test passes.  %s (%s)" % (m["name"], m["what"], m["file"]))
        else:
            caught += 1
            print("%-22s caught: %-24s %s" % (m["name"], res, m["what"]))
    print("%d deliberate errors: %d caught, %d missed%s%s" % (
        caught + len(missed), caught, len(missed),
        (", %d not applicable to this tree" % len(na)) if na else "",
        (", %d did not compile" % len(bad)) if bad else ""))
    if a.keep:
        print("kept: %s" % tmp)
    else:
        shutil.rmtree(tmp, ignore_errors=True)
    unexpected = [x for x in missed if x not in allowed]
    sys.exit(1 if (unexpected or bad or na) else 0)
