#!/usr/bin/env python3
"""Does tools/test_cloud.c notice when src/cloud.c is wrong?

Each entry of MUTANTS is one deliberate error: a piece of text of src/cloud.c and what to put in
its place. For every one the script writes a copy of cloud.c with that single change into a
temporary directory, compiles the test against it and runs it on the shipped inputs, exactly as
`make test` does. The test must fail (or the program stop or crash): a mutant the test lets
through is printed as MISSED and the script exits with status 1. Nothing in the tree is written.

    uv run --no-project python -I tools/mutate_cloud.py            # the tree this script is in
    uv run --no-project python -I tools/mutate_cloud.py --tree ../versions/snape_v3/snape_v3.5.2_radiation_module
    uv run --no-project python -I tools/mutate_cloud.py --only s0-term --keep

--tree runs the same errors against another tree's sources and its own test (used on 2026-11-17
to show that the test rebuilt on Read_Cloud catches everything the test before it caught); an
error whose text that tree's cloud.c does not have is reported as "not applicable" there (the
nine "droplets-..." errors, for a tree from before the droplets became one value).
--allow-missed NAME[,NAME...] names mutants that are known to pass (none at present).

Not part of `make test`: it compiles the test once per error (about a minute in all).
Written for docs/adr/0017. Keep the list in step with cloud.c: an entry whose text is no longer
found exactly once is an error of this script, not of the model, and is reported as such.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

MUTANTS = [
    # ---- Scheme 0's term and Jacobian
    dict(name="s0-term", what="Scheme 0: the exhaustion guard takes half the liquid",
         old="const double F = kc*fmax(g - cl->nsat[level][p], -q);",
         new="const double F = kc*fmax(g - cl->nsat[level][p], -0.5*q);"),
    dict(name="s0-pinned", what="Scheme 0: the liquid over a pinned vapour grows instead of evaporating",
         old="            ydot[cl->liq[p]] -= kc*q;\n            continue;",
         new="            ydot[cl->liq[p]] += kc*q;\n            continue;"),
    dict(name="s0-jac-branch", what="Scheme 0 Jacobian: the branch is chosen by supersaturation alone",
         old="if ( g - cl->nsat[level][p] >= -q ) {   /* F = kc (g - n_sat) */",
         new="if ( g - cl->nsat[level][p] >= 0.0 ) {   /* F = kc (g - n_sat) */"),
    dict(name="s0-jac-entry", what="Scheme 0 Jacobian: the evaporating branch lacks its vapour-row entry",
         old="            J[cl->slot_gl[p]] += kc;\n            J[cl->slot_ll[p]] -= kc;",
         new="            J[cl->slot_ll[p]] -= kc;"),
    # ---- which line gets which term
    dict(name="dispatch-scheme0", what="under scheme 0 only the listed lines get Scheme 0's term",
         old="    if ( cl->relax[p] || cl->scheme == 0 ) return 0;",
         new="    if ( cl->relax[p] ) return 0;"),
    dict(name="dispatch-none", what="scheme = none no longer overrides the relaxation list",
         old="    if ( cl->scheme == CLOUD_SCHEME_NONE ) return CLOUD_SCHEME_NONE;\n    if ( p == cl->p_ice )",
         new="    if ( p == cl->p_ice )"),
    dict(name="dispatch-ice-scheme0", what="the ice line gets no term under scheme 0 unless listed",
         old="return ( cl->relax[p] || cl->scheme == 0 ) ? CLOUD_SCHEME_ICE : CLOUD_SCHEME_NONE;",
         new="return ( cl->relax[p] ) ? CLOUD_SCHEME_ICE : CLOUD_SCHEME_NONE;"),
    dict(name="dispatch-s1", what="under scheme 1 the acid and the water are also given Scheme 0's term",
         old="    if ( cl->scheme == 1 && (p == cl->p_acid || p == cl->p_water) ) return 1;",
         new="    if ( cl->scheme == 1 && (p == cl->p_acid || p == cl->p_water) ) return 0;"),
    dict(name="rhs-relax", what="the relaxation lines get no term under scheme 1",
         old="    if ( cl->scheme == 0 || cl->nrelax > 0 ) S0_Rhs_Level(cl, level, y, ydot);",
         new="    if ( cl->scheme == 0 ) S0_Rhs_Level(cl, level, y, ydot);"),
    dict(name="jac-ice-missing", what="the ice term has no Jacobian",
         old="    if ( cl->p_ice >= 0 && Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE ) Ice_Jac_Level(cl, level, y, J);",
         new="    if ( 0 && cl->p_ice >= 0 && Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE ) Ice_Jac_Level(cl, level, y, J);"),
    # ---- the curves
    dict(name="svp-ln-poly", what="LN_POLY: the third term divided by T instead of T^2",
         old="return c[0] + c[1]/T + c[2]/(T*T) + c[3]/(T*T*T) + c[4]/(T*T*T*T) + c[5]/(T*T*T*T*T);",
         new="return c[0] + c[1]/T + c[2]/T + c[3]/(T*T*T) + c[4]/(T*T*T*T) + c[5]/(T*T*T*T*T);"),
    dict(name="svp-ln-tpoly", what="LN_TPOLY: log10 for the natural logarithm",
         old="return c[0] + c[1]/T + c[2]*log(T) + c[3]*T + c[4]/(T*T) + c[5]*T*T;",
         new="return c[0] + c[1]/T + c[2]*log10(T) + c[3]*T + c[4]/(T*T) + c[5]*T*T;"),
    dict(name="svp-numden", what="saturation number density ten times too large",
         old="return SVP_bar(form, c, T) * 1.0e5 / (KBOLTZMANN * T) * 1.0e-6;",
         new="return SVP_bar(form, c, T) * 1.0e5 / (KBOLTZMANN * T) * 1.0e-5;"),
    # ---- names, lists and the readers' refusals
    dict(name="name-ice", what="a vapour's name no longer skips its ice line",
         old="if ( strcmp(spc_var_names[cl->gas[p]], name) == 0 && p != cl->p_ice ) { ngas++; pgas = p; }",
         new="if ( strcmp(spc_var_names[cl->gas[p]], name) == 0 ) { ngas++; pgas = p; }"),
    dict(name="list-twice", what="a line listed twice is accepted",
         old="        if ( cl->relax[found] ) {",
         new="        if ( 0 && cl->relax[found] ) {"),
    dict(name="list-none-and-names", what="'none' beside a name is accepted",
         old="    if ( ntok == 0 || (none && (ntok > 1 || cl->nrelax > 0)) ) {",
         new="    if ( ntok == 0 ) {"),
    dict(name="svp-second-row", what="a second svp row for a line is accepted",
         old="        if ( seen[pair] ) {",
         new="        if ( 0 && seen[pair] ) {"),
    dict(name="svp-missing-row", what="a line without an svp row is accepted",
         old="        if ( !seen[p] ) {",
         new="        if ( 0 && !seen[p] ) {"),
    dict(name="ccn-rows", what="a nuclei profile of one row is accepted",
         old="    if ( n_ccn < 2 ) {",
         new="    if ( n_ccn < 1 ) {"),
    dict(name="ccn-above", what="the nuclei are held above their table instead of zero",
         old="        else if ( alt_km[i] > alt_particle[n_ccn-1] ) ccn[i] = 0.0;",
         new="        else if ( alt_km[i] > alt_particle[n_ccn-1] ) ccn[i] = particle_read[n_ccn-1];"),
    dict(name="s1-needs-pairs", what="scheme 1 runs without the acid or the water line for itself",
         old="    if ( cl->p_acid < 0 || cl->p_water < 0 ) {",
         new="    if ( 0 && (cl->p_acid < 0 || cl->p_water < 0) ) {"),
    dict(name="s1-ice-as-water", what="scheme 1 may take the ice line for the droplet water",
         old="        if ( cl->relax[p] || p == cl->p_ice ) continue;     /* the ice line is never the droplet water */",
         new="        if ( cl->relax[p] ) continue;     /* the ice line is never the droplet water */"),
    dict(name="pinned-flag", what="no vapour is marked as pinned at the bottom",
         old="if ( ind_fix_bottom[i] == cl->gas[p] ) cl->gas_pinned[p] = 1;",
         new="if ( ind_fix_bottom[i] == cl->gas[p] ) cl->gas_pinned[p] = 0;"),
    dict(name="solution-reference", what="the acid's solution correction referred to the wrong end of the table",
         old="cl->zdu_acid[j][i]  = data[j][i][2] - data[j][CLOUD_NZX-1][2];",
         new="cl->zdu_acid[j][i]  = data[j][i][2] - data[j][0][2];"),
    # ---- Scheme 1
    dict(name="s1-nucleus", what="Scheme 1: the droplet diameter without the nucleus volume",
         old="(4.0 * pi * rho_d) + S1_R_S * S1_R_S * S1_R_S);",
         new="(4.0 * pi * rho_d));"),
    dict(name="s1-stokes", what="Scheme 1: the Stokes velocity with 2/7 for 2/9",
         old="v_stokes = -2.0 / 9.0 * (Dp / 2.0) * (Dp / 2.0)",
         new="v_stokes = -2.0 / 7.0 * (Dp / 2.0) * (Dp / 2.0)"),
    dict(name="s1-kelvin", what="Scheme 1: the acid's Kelvin factor with 2 for 4",
         old="exp(4.0 * sigma * M_H2SO4 / (R_gas * temp * rho_drop * Dp));",
         new="exp(2.0 * sigma * M_H2SO4 / (R_gas * temp * rho_drop * Dp));"),
    dict(name="s1-ratio-floor", what="Scheme 1: the floor of the molar ratio 0.05 for 0.03",
         old="#define S1_M_RATIO_MIN       0.03 ",
         new="#define S1_M_RATIO_MIN       0.05 "),
    dict(name="s1-guard", what="Scheme 1: no exhaustion guard",
         old="        } else if ( rate < floor ) {",
         new="        } else if ( 0 && rate < floor ) {"),
    dict(name="s1-pinned", what="Scheme 1: the pinned bottom vapour is not a reservoir",
         old="const int pinned   = ( level == 0 && cl->gas_pinned[pair_of[i]] );",
         new="const int pinned   = 0;"),
    dict(name="s1-jac-sign", what="Scheme 1 Jacobian: the liquid rows' liquid derivatives with the wrong sign",
         old="            J[cl->slot_qq[p][pr[j]]] += dFdq[i][j];",
         new="            J[cl->slot_qq[p][pr[j]]] -= dFdq[i][j];"),
    dict(name="s1-jac-vapour", what="Scheme 1 Jacobian: the liquid row lacks the vapour derivative",
         old="        J[cl->slot_lg[p]] += t0.dFdg[i];",
         new="        J[cl->slot_lg[p]] += 0.5*t0.dFdg[i];"),
    dict(name="density-fit", what="droplet density: one coefficient of the fit changed in the second digit",
         old="{ 0.7681724, ",
         new="{ 0.7781724, "),
    dict(name="tension-seam", what="surface tension: the seam between the two fits at 300 K for 305 K",
         old="#define S1_SIGMA_T_SEAM  305.0 ",
         new="#define S1_SIGMA_T_SEAM  300.0 "),
    # ---- the droplets as one value (Droplets, Cloud_Droplets; docs/adr/0017)
    dict(name="droplets-neq", what="droplets: the water's equilibrium number density left as a mixing ratio",
         old="    dr->d.n_eq[1] = dr->svmr[1] * cl->nM[level];",
         new="    dr->d.n_eq[1] = dr->svmr[1];"),
    dict(name="droplets-rate", what="droplets: the acid's rate coefficient not converted to s-1",
         old="    dr->d.C[0] = dr->factor[0] / cl->nM[level];",
         new="    dr->d.C[0] = dr->factor[0];"),
    dict(name="droplets-mass", what="droplets: the mass loading one per cent too large",
         old="    d->mass            = mass_total;",
         new="    d->mass            = 1.01*mass_total;"),
    dict(name="droplets-number", what="droplets: the number is not the nuclei's",
         old="    d->number          = num_den_CCN_lev;",
         new="    d->number          = 1.0;"),
    dict(name="droplets-liquid", what="droplets: has_liquid needs both liquids",
         old="    d->has_liquid      = ( n_acid > 0.0 || n_water > 0.0 );",
         new="    d->has_liquid      = ( n_acid > 0.0 && n_water > 0.0 );"),
    dict(name="droplets-composition", what="droplets: the reported composition is not the one the properties were taken at",
         old="    d->w_acid          = w_acid;",
         new="    d->w_acid          = 0.5*(w_acid + 1.0);"),
    dict(name="droplets-ice", what="ice: the equilibrium pressure taken from the droplets is the acid's",
         old="{ *s1 = 1; return dr.d.n_eq[1]; }",
         new="{ *s1 = 1; return dr.d.n_eq[0]; }"),
    dict(name="droplets-settling", what="settling: half the droplets' velocity",
         old="{ S1_Droplet(cl, k, y[k*NVAR + iqa], y[k*NVAR + iqw], &d); v[k] = d.v_settle; }",
         new="{ S1_Droplet(cl, k, y[k*NVAR + iqa], y[k*NVAR + iqw], &d); v[k] = 0.5*d.v_settle; }"),
    dict(name="droplets-everywhere", what="droplets: reported where there are no nuclei",
         old="    if ( !S1_Droplets(cl, level, y_level[cl->liq[cl->p_acid]], y_level[cl->liq[cl->p_water]], &dr) ) return 0;\n    *d = dr.d;\n    return 1;",
         new="    S1_Droplets(cl, level, y_level[cl->liq[cl->p_acid]], y_level[cl->liq[cl->p_water]], &dr);\n    *d = dr.d;\n    return 1;"),
    # ---- the ice term
    dict(name="ice-gate", what="ice: the gate's ramp starts at the ice saturation instead of ending there",
         old="    double th = (neq - (1.0 - eps)*n_i) / (eps*n_i);",
         new="    double th = (neq - n_i) / (eps*n_i);"),
    dict(name="ice-freezing-bound", what="ice: freezing is not limited by the droplet water",
         old="    if ( Ff > kc*ql )  { Ff = kc*ql;  b |= 32; }",
         new="    if ( 0 && Ff > kc*ql )  { Ff = kc*ql;  b |= 32; }"),
    dict(name="ice-wiring", what="ice: the liquidus exchange adds to the droplet water instead of taking from it",
         old="    ydot[cl->liq[cl->p_h2o]] -= Ff;",
         new="    ydot[cl->liq[cl->p_h2o]] += Ff;"),
    dict(name="ice-neq", what="ice: without droplets the equilibrium pressure is the ice's own",
         old="    return cl->nsat[level][cl->p_h2o];\n}",
         new="    return cl->nsat[level][cl->p_ice];\n}"),
    dict(name="ice-jac-gate", what="ice Jacobian: the deposition's entries without the gate",
         old="        J[cl->slot_gg[pi]] -= kc*th;\n        J[cl->slot_lg[pi]] += kc*th;",
         new="        J[cl->slot_gg[pi]] -= kc;\n        J[cl->slot_lg[pi]] += kc;"),
    # ---- the settling
    dict(name="settling-donor", what="settling: the flux takes the receiving cell's concentration",
         old="fluxh[lev] = v_h[lev] * ((v_h[lev] < 0.0) ? n_phase[lev] : n_phase[lev-1]);",
         new="fluxh[lev] = v_h[lev] * ((v_h[lev] < 0.0) ? n_phase[lev-1] : n_phase[lev]);"),
    dict(name="settling-jac", what="settling Jacobian: the diagonal entry of the lower interface with the wrong sign",
         old="if ( v_h[k] < 0.0 ) { if ( y[r] >= 0.0 )      J_data[diag]  += v_h[k] / dz; }",
         new="if ( v_h[k] < 0.0 ) { if ( y[r] >= 0.0 )      J_data[diag]  -= v_h[k] / dz; }"),
    dict(name="settling-interface", what="settling: the interface velocity is the upper level's, not interpolated",
         old="        v_h[lev] = v[lev-1] + (v[lev] - v[lev-1]) / (xip - xim) * (xi - xim);",
         new="        v_h[lev] = v[lev];"),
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
    ap.add_argument("--tree", default=os.path.dirname(here), help="the directory with src/, tools/, input/, config.ini")
    ap.add_argument("--only", default="", help="comma-separated mutant names")
    ap.add_argument("--allow-missed", default="", help="comma-separated mutants that may pass the test")
    ap.add_argument("--keep", action="store_true", help="keep the temporary directory (mutated sources, outputs)")
    ap.add_argument("--cc", default="gcc")
    a = ap.parse_args()
    tree = os.path.abspath(a.tree)
    src = open(os.path.join(tree, "src", "cloud.c")).read()
    only = [x for x in a.only.split(",") if x]
    allowed = [x for x in a.allow_missed.split(",") if x]
    names = [m["name"] for m in MUTANTS]
    assert len(set(names)) == len(names), "duplicate mutant names"
    for x in only + allowed:
        if x not in names:
            sys.exit("no mutant named '%s'" % x)

    # the species list of the tree's configuration, as the Makefile asks for it
    rc, out = run([sys.executable, os.path.join(tree, "tools", "gen_snape_kernels.py"), "--config",
                   os.path.join(tree, "config.ini"), "--print-inputs"], tree, 120)
    if rc != 0:
        sys.exit("gen_snape_kernels.py --print-inputs failed:\n" + out)
    species = out.splitlines()[0].strip()

    # the two SVP files, as the Makefile picks them (since 2026-11-20): the network's own, beside its species
    # list, when they are there (the JPL network), the ones at input/ otherwise (the Stolzenbach network's)
    def svp(name):
        own = os.path.join(os.path.dirname(species), name)
        return own if os.path.exists(own) else "input/" + name
    args = [species, "input/alt_Venus.txt", "input/atm_Venus_Bkzz.txt", svp("svp_dai2022.txt"),
            "input/cloud_number_density.txt", "input/Zeleznik_1991", svp("svp.txt")]

    tmp = tempfile.mkdtemp(prefix="mutate_cloud_")
    env_tmp = os.path.join(tmp, "tmp")
    os.makedirs(env_tmp)
    os.environ["TMPDIR"] = env_tmp          # the test's own temporary files

    def build_and_run(tag, text):
        d = os.path.join(tmp, tag)
        os.makedirs(d)
        open(os.path.join(d, "cloud.c"), "w").write(text)
        exe = os.path.join(d, "test_cloud")
        # since 2026-11-18 the test reads the species list and the atmosphere with the model's readers
        # (a tree before that day has no text_input.c and its test does not need initialize.c)
        more = ([os.path.join(tree, "src", "initialize.c"), os.path.join(tree, "src", "text_input.c")]
                if os.path.exists(os.path.join(tree, "src", "text_input.c")) else [])
        # and since the column system of that day deriv_jacob.c, which the test takes the Jacobian's pattern
        # from, calls the rate coefficients and the radiation scheme
        if os.path.exists(os.path.join(tree, "src", "headers", "jacobian_layout.h")):
            more += [os.path.join(tree, "src", "update_rcoef.c"), os.path.join(tree, "src", "radiation.c")]
        rc, out = run([a.cc, "-I" + os.path.join(tree, "src"), "-o", exe, os.path.join(tree, "tools", "test_cloud.c"),
                       os.path.join(d, "cloud.c"), os.path.join(tree, "src", "utils.c"),
                       os.path.join(tree, "src", "deriv_jacob.c")] + more + ["-lm"], tree, 300)
        if rc != 0:
            return "does not compile", out
        rc, out = run([exe] + args, tree, 300)
        open(os.path.join(d, "output.txt"), "w").write(out)
        nfail = sum(1 for line in out.splitlines() if line.startswith("FAIL"))
        if rc == 0:
            return "passes", out
        if nfail:
            return "fails (%d checks)" % nfail, out
        return "stops (exit status %d)" % rc, out

    print("tree: %s" % tree)
    res, out = build_and_run("unchanged", src)
    print("%-22s %s" % ("unchanged", res))
    if res != "passes":
        print(out[-2000:])
        sys.exit("the test does not pass on the unchanged cloud.c; nothing to measure")

    missed, bad, na, caught = [], [], [], 0
    for m in MUTANTS:
        if only and m["name"] not in only:
            continue
        n = src.count(m["old"])
        if n != 1:
            na.append(m["name"])
            print("%-22s not applicable: its text occurs %d times in this cloud.c" % (m["name"], n))
            continue
        res, out = build_and_run(m["name"], src.replace(m["old"], m["new"]))
        if res == "does not compile":
            bad.append(m["name"])
            print("%-22s DOES NOT COMPILE (an error of this script)\n%s" % (m["name"], out[-800:]))
        elif res == "passes":
            missed.append(m["name"])
            print("%-22s MISSED: the test passes.  %s" % (m["name"], m["what"]))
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
    sys.exit(1 if (unexpected or bad) else 0)


if __name__ == "__main__":
    main()
