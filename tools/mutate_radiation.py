#!/usr/bin/env python3
"""Does tools/test_radiation.c notice when src/radiation.c is wrong?

Each entry of MUTANTS is one deliberate error: a piece of text of src/radiation.c and what to put
in its place. For every one the script writes a copy of radiation.c with that single change into
a temporary directory, compiles the test against it and runs it, exactly as `make test` does.
The test must fail: a mutant the test lets through is printed as MISSED and the script exits with
status 1. Nothing in the tree is written.

    uv run --no-project python -I tools/mutate_radiation.py
    uv run --no-project python -I tools/mutate_radiation.py --only actinic-diffuse --keep

These are the thirteen errors of 2026-11-17 (docs/adr/0016): the first six checks of the test
let "actinic-diffuse" through, which is why its seventh check exists. Not part of `make test`.
Keep the list in step with radiation.c: an entry whose text is no longer found exactly once is
an error of this script, not of the model, and is reported as such. tools/mutate_cloud.py is the
same thing for the cloud schemes.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

MUTANTS = [
    dict(name="beam-slant", what="the direct beam ignores the slant path",
         old="fl->direct_beam[i][j] = stel_flux[j]*exp(tau[i][j]/angle_cos);",
         new="fl->direct_beam[i][j] = stel_flux[j]*exp(tau[i][j]/(-1.0));"),
    dict(name="albedo-direct", what="the bottom reflects the diffuse flux only",
         old="fnew = bottom_albedo*( fl->diffuse_down[0][j] + mu0*fl->direct_beam[0][j] );",
         new="fnew = bottom_albedo*( fl->diffuse_down[0][j] );"),
    dict(name="junction-weight", what="the junction weight of the two resolutions",
         old="actinic_flux[i][NWAVE12-1] * (BINRES12+BINRES23) * 0.5;",
         new="actinic_flux[i][NWAVE12-1] * (BINRES23) * 0.5;"),
    dict(name="level-table-albedo", what="the per-level table ignored in the albedo",
         old="total_absorp += ( ( ab->cross_lev[k] != NULL ) ? ab->cross_lev[k][(size_t)i*NWAVE13+j] : ab->cross[k][j] )*n_k;",
         new="total_absorp += ( ab->cross[k][j] )*n_k;"),
    dict(name="level-table-depth", what="the per-level table ignored in the optical depth",
         old="const double *sig = ( ab->cross_lev[j] != NULL ) ? ab->cross_lev[j] + (size_t)i*NWAVE13 : ab->cross[j];",
         new="const double *sig = ab->cross[j];"),
    dict(name="asymmetry-weight", what="the asymmetry factor unweighted",
         old="total_scat_g += ab->cross[k][j]*n_k*ab->asym[k][j];",
         new="total_scat_g += ab->cross[k][j]*n_k;"),
    dict(name="source-sign", what="the upward source term of a layer with the wrong sign",
         old="i_u[i][j]   = phi[i][j]*g_p*(fl->direct_beam[i][j]*angle_cos*-1.0) - ",
         new="i_u[i][j]   = phi[i][j]*g_p*(fl->direct_beam[i][j]*angle_cos*-1.0) + "),
    dict(name="cold-start", what="every call starts from a zero field",
         old="    /* Top boundary: no downward diffuse flux. The sweeps never write this row. */",
         new="    memset( fl, 0, sizeof(*fl) );"),
    dict(name="albedo-cap", what="the cap of the single-scattering albedo removed",
         old="if( lo->w0[i][j] > (1.0-1.0e-8) ){ lo->w0[i][j] = 1.0-1.0e-8; }",
         new=""),
    dict(name="diurnal-factor", what="the diurnal factor not applied",
         old="k_coef[i*NREACT+istrt+j] = val_tmp1 * diurnal_factor;",
         new="k_coef[i*NREACT+istrt+j] = val_tmp1;"),
    dict(name="branch-first", what="the branching ratio of the first wavelength dropped",
         old="val_tmp1 = ph->branch[j][0] * sig_ph[0] * actinic_flux[i][0] * ",
         new="val_tmp1 = sig_ph[0] * actinic_flux[i][0] * "),
    dict(name="actinic-diffuse", what="the actinic flux without the diffuse part",
         old="total_flux = avg_direct_beam + 0.5*( fl->diffuse_up[i][j] + fl->diffuse_up[i+1][j] + ",
         new="total_flux = avg_direct_beam + 0.0*( fl->diffuse_up[i][j] + fl->diffuse_up[i+1][j] + "),
    dict(name="one-sweep", what="one pair of sweeps only (no iteration)",
         old="} while( change > PHOTO_ITER_TOL && nsweep < PHOTO_ITER_MAX );",
         new="} while( 0 );"),
]


def run(cmd, cwd, timeout):
    try:
        r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
        return r.returncode, r.stdout.decode(errors="replace")
    except subprocess.TimeoutExpired as e:
        return 124, (e.stdout or b"").decode(errors="replace") + "\n[timed out]"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", default=os.path.dirname(here), help="the directory with src/ and tools/")
    ap.add_argument("--only", default="", help="comma-separated mutant names")
    ap.add_argument("--allow-missed", default="", help="comma-separated mutants that may pass the test")
    ap.add_argument("--keep", action="store_true", help="keep the temporary directory (mutated sources, outputs)")
    ap.add_argument("--cc", default="gcc")
    a = ap.parse_args()
    tree = os.path.abspath(a.tree)
    src = open(os.path.join(tree, "src", "radiation.c")).read()
    only = [x for x in a.only.split(",") if x]
    allowed = [x for x in a.allow_missed.split(",") if x]
    names = [m["name"] for m in MUTANTS]
    assert len(set(names)) == len(names), "duplicate mutant names"
    for x in only + allowed:
        if x not in names:
            sys.exit("no mutant named '%s'" % x)

    tmp = tempfile.mkdtemp(prefix="mutate_radiation_")

    def build_and_run(tag, text):
        d = os.path.join(tmp, tag)
        os.makedirs(d)
        open(os.path.join(d, "radiation.c"), "w").write(text)
        exe = os.path.join(d, "test_radiation")
        # since 2026-11-18 radiation.c reads its tables with the shared primitives of text_input.c
        more = ([os.path.join(tree, "src", "text_input.c")]
                if os.path.exists(os.path.join(tree, "src", "text_input.c")) else [])
        rc, out = run([a.cc, "-O2", "-Wno-unused-result", "-I" + os.path.join(tree, "src"), "-o", exe,
                       os.path.join(tree, "tools", "test_radiation.c"), os.path.join(d, "radiation.c"),
                       os.path.join(tree, "src", "utils.c")] + more + ["-lm"], tree, 300)
        if rc != 0:
            return "does not compile", out
        rc, out = run([exe], tree, 300)
        open(os.path.join(d, "output.txt"), "w").write(out)
        nfail = sum(1 for line in out.splitlines() if "FAIL" in line)
        if rc == 0:
            return "passes", out
        if nfail:
            return "fails (%d checks)" % nfail, out
        return "stops (exit status %d)" % rc, out

    print("tree: %s" % tree)
    res, out = build_and_run("unchanged", src)
    print("%-20s %s" % ("unchanged", res))
    if res != "passes":
        print(out[-2000:])
        sys.exit("the test does not pass on the unchanged radiation.c; nothing to measure")

    missed, bad, na, caught = [], [], [], 0
    for m in MUTANTS:
        if only and m["name"] not in only:
            continue
        n = src.count(m["old"])
        if n != 1:
            na.append(m["name"])
            print("%-20s not applicable: its text occurs %d times in this radiation.c" % (m["name"], n))
            continue
        res, out = build_and_run(m["name"], src.replace(m["old"], m["new"]))
        if res == "does not compile":
            bad.append(m["name"])
            print("%-20s DOES NOT COMPILE (an error of this script)\n%s" % (m["name"], out[-800:]))
        elif res == "passes":
            missed.append(m["name"])
            print("%-20s MISSED: the test passes.  %s" % (m["name"], m["what"]))
        else:
            caught += 1
            print("%-20s caught: %-22s %s" % (m["name"], res, m["what"]))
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


if __name__ == "__main__":
    main()
