#!/usr/bin/env python3
# ==============================================================================
# gen_snape_kernels.py
#
# Generate SNAPE's explicit, lookup-free chemistry kernels from the network
# files, and keep the dependent compile-time #defines in sync. The five files
# are the BUILD inputs named by the run configuration (config.ini; --config PATH,
# default <repo>/config.ini; read for this script by tools/build_inputs, the
# model's own configuration reader, see section 0):
#   [network]   species_names      (species order -> y[] / conc_fix[] indices)
#   [network]   reactions          (reaction order -> k[] positions)
#   [boundary]  bottom_vmr         (species pinned at the bottom -> NFIXBOTTOM)
#   [radiation] cross_section_list (absorbers, then Rayleigh scatterers ->
#                                   IRAYLEIGH, NCRSAB; each must be a species)
#   [atmosphere] altitude          (level-centre altitudes -> NLEVEL, since
#                                   2026-10-28; the model's arrays are static)
# and
#   1. writes src/headers/network_generated.h: per-level reaction rates, RHS
#      and Jacobian as straight-line C, the per-level Jacobian sparsity pattern, the photolysed
#      species table, the condensation pairs (gen_cond_gas/gen_cond_liq, from the
#      network's condensation block "[ gas -> liquid ]"; both must be variable
#      species) with the Jacobian slots a cloud scheme's exchange term writes
#      (gen_cond_slot_lg: (liquid, gas) of each pair; gen_cond_slot_gq/_qq: the
#      vapour row and the liquid row of each pair against the liquid column of
#      EVERY pair, because Scheme 1's term depends on the droplet composition,
#      i.e. on both liquids; the sparsity pattern always carries them) and
#      SNAPE_NETWORK_HASH; and
#   2. rewrites the derived #defines in src/headers/Parameters.h in place
#      (NVAR, NFIX, INDSPCM, NTWOBODY, NTHREEBODY, NPHOTO, NREACT, NCLDRCT,
#      NFIXBOTTOM, NCRSAB, IRAYLEIGH, NLEVEL) so editing the input files needs
#      no hand-edited counts.
#
# Every count is DERIVED from the input files. The parsing rules mirror the C
# readers in src/initialize.c (keep them in step): blank lines and '#' comments
# are ignored; a reaction line is "<id> [ formula ] columns" and the number of
# leading numbers after ']' classifies it (3 two-body, 6 three-body, none with a
# token photolysis, none without condensation); species_names.txt has a
# "variable species:" block then a "fixed species:" block.
#
# The generated Jacobian is analytic (zero-safe). Standard library only; run
# with any Python 3 (the Makefile uses `uv run --no-project` by default).
# `--print-inputs` only prints the five resolved build-input paths. The
# Makefile runs this script on every build (it is sub-second) because make's
# timestamps cannot tell which configuration a header was generated from; the
# header and Parameters.h are rewritten only when their content changes.
# ==============================================================================

import argparse
import os
import re
import subprocess
import sys

HERE        = os.path.dirname(os.path.abspath(__file__))
ROOT        = os.path.dirname(HERE)
CONFIG_FILE = os.path.join(ROOT, "config.ini")      # default; --config overrides
SPC_FILE = NET_FILE = BC_FILE = CRS_FILE = ALT_FILE = None   # set by load_config()
CONFIG_PATH = None                                           # set by load_config()
CONFIG_READER = os.path.join(HERE, "build_inputs")           # the model's configuration reader; --config-reader overrides
OUT_FILE    = os.path.join(ROOT, "src", "headers", "network_generated.h")
PARAMS_FILE = os.path.join(ROOT, "src", "headers", "Parameters.h")


def die(msg):
    sys.stderr.write("gen_snape_kernels: ERROR: %s\n" % msg)
    sys.exit(1)


def warn(msg):
    sys.stderr.write("gen_snape_kernels: WARNING: %s\n" % msg)


def fnv1a64(data):
    """64-bit FNV-1a over bytes. Reproduced in C (initialize.c) for the staleness guard."""
    h = 0xcbf29ce484222325
    for b in data:
        h ^= b
        h = (h * 0x100000001b3) & 0xFFFFFFFFFFFFFFFF
    return h


def content_lines(path):
    """(lineno, stripped line) for every non-blank, non-comment line."""
    out = []
    for i, raw in enumerate(open(path, encoding="utf-8").read().splitlines(), start=1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        out.append((i, s))
    return out


def tokens(path):
    """The blank-separated tokens of a file that is a list without a row structure (the altitude
    grid, the absorber list); a '#' starts a comment that runs to the end of its line. The same
    rule as Text_Next_Token of src/text_input.c, which the model reads these two files with."""
    out = []
    for raw in open(path, encoding="utf-8").read().splitlines():
        out.extend(raw.split("#", 1)[0].split())
    return out


# ------------------------------------------------------------------------------
# 0. Run configuration. The generator does not read it: src/config.c is the one
#    reader (docs/adr/0003 as amended on 2026-11-18). tools/build_inputs, which
#    the Makefile builds from src/config.c, parses and validates the file with
#    the binary's own code and prints the five build inputs; the generator runs
#    it. (Until that day this section was a parser that mirrored the C reader
#    line for line, a copy of the key list and a copy of the value rules, and
#    nothing checked that the two readers accepted the same files.) Only the
#    five build inputs are checked for existence here; the binary checks the
#    rest at start-up.
# ------------------------------------------------------------------------------
def load_config(path, reader):
    """Ask the model's configuration reader for the build inputs; set SPC_FILE, NET_FILE, BC_FILE,
    CRS_FILE, ALT_FILE; return the configuration's absolute path."""
    global SPC_FILE, NET_FILE, BC_FILE, CRS_FILE, ALT_FILE, CONFIG_PATH
    path = os.path.abspath(path)
    CONFIG_PATH = path
    if not os.path.isfile(path):
        die("cannot open run configuration %s" % path)
    if not os.path.isfile(reader):
        die("%s is not there. It is the model's configuration reader as a small program, built from "
            "src/config.c: run `make` (or `make generate`), which builds it before it runs this script"
            % reader)
    r = subprocess.run([reader, path], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = r.stdout.decode(errors="replace")
    if r.returncode != 0:
        die("the model's configuration reader (src/config.c) refuses %s:\n%s" % (path, out.strip()))
    lines = out.splitlines()
    if len(lines) != 5:
        die("%s printed %d lines for %s, five build inputs were expected:\n%s" % (reader, len(lines), path, out))
    SPC_FILE, NET_FILE, BC_FILE, CRS_FILE, ALT_FILE = lines
    for key, p in (("[network] species_names", SPC_FILE), ("[network] reactions", NET_FILE),
                   ("[boundary] bottom_vmr", BC_FILE), ("[radiation] cross_section_list", CRS_FILE),
                   ("[atmosphere] altitude", ALT_FILE)):
        if not os.path.isfile(p):
            die("%s: %s = %s: no such file" % (path, key, p))
    return path


# ------------------------------------------------------------------------------
# 1. Species. "variable species:" block -> indices 0..NVAR-1, then
#    "fixed species:" block -> NVAR..NSPEC-1. Mirrors the reader in initialize.c.
# ------------------------------------------------------------------------------
def read_species():
    var, fix, mode = [], [], None
    for lineno, s in content_lines(SPC_FILE):
        low = s.lower()
        if low.startswith("variable species"):
            mode = "var"
            continue
        if low.startswith("fixed species"):
            mode = "fix"
            continue
        name = s.split()[0]
        if mode == "var":
            var.append(name)
        elif mode == "fix":
            fix.append(name)
        else:
            die("species file line %d: %r appears before a 'variable species:' or "
                "'fixed species:' header" % (lineno, name))
    if not var or not fix:
        die("species file: empty variable or fixed species list")
    allnames = var + fix
    dups = sorted({n for n in allnames if allnames.count(n) > 1})
    if dups:
        die("species file: duplicate species names: %s" % ", ".join(dups))
    if "M" not in fix:
        die("species file: fixed species 'M' (total number density) not found")
    nvar, nfix = len(var), len(fix)
    name2idx = {}
    for i, n in enumerate(var):
        name2idx[n] = i
    for i, n in enumerate(fix):
        name2idx[n] = nvar + i
    return name2idx, var, fix, nvar, nfix, fix.index("M")


# ------------------------------------------------------------------------------
# 2. Reactions. Split LHS/RHS on '->', terms on '+'; a leading digit is the
#    stoichiometric coefficient; identical species on one side are combined.
# ------------------------------------------------------------------------------
def parse_side(side):
    order, stoich = [], {}
    for term in side.split("+"):
        toks = term.split()
        if not toks:
            continue
        tok = toks[0]
        if tok[0] in "23456789":
            s, name = int(tok[0]), tok[1:]
        else:
            s, name = 1, tok
        if name in stoich:
            stoich[name] += s
        else:
            stoich[name] = s
            order.append(name)
    return [(n, stoich[n]) for n in order]


def parse_reaction(content, name2idx, pos, lineno):
    if "->" not in content:
        die("network line %d (position %d) has no '->': %r" % (lineno, pos, content))
    lhs, rhs = content.split("->", 1)
    react, prod = parse_side(lhs), parse_side(rhs)
    if not react or not prod:
        die("network line %d: empty reactant or product side: %r" % (lineno, content))
    if len(react) > 3 or len(prod) > 3:
        die("network line %d: more than 3 distinct reactants or products: %r" % (lineno, content))

    def resolve(pairs):
        out = []
        for name, s in pairs:
            if name not in name2idx:
                die("network line %d: unknown species %r in %r" % (lineno, name, content))
            out.append((name2idx[name], s))
        return out

    return {"react": resolve(react), "prod": resolve(prod),
            "str": " ".join(content.split()), "line": lineno}


def _n_leading_floats(tokens):
    n = 0
    for t in tokens:
        try:
            float(t)
            n += 1
        except ValueError:
            break
    return n


def classify(after_bracket):
    toks = after_bracket.split()
    nf = _n_leading_floats(toks)
    if nf == 3:
        return "twobody", toks
    if nf == 6:
        return "threebody", toks
    if nf == 0 and toks:
        return "photo", toks
    if nf == 0:
        return "cond", toks
    return None, toks


def read_network(name2idx, var, fix):
    classed = []
    for lineno, s in content_lines(NET_FILE):
        if "[" not in s or "]" not in s or s.index("]") < s.index("["):
            die("network line %d: expected '<id> [ formula ] ...': %r" % (lineno, s))
        content = s[s.index("[") + 1: s.index("]")].strip()
        after = s[s.index("]") + 1:]
        klass, toks = classify(after)
        if klass is None:
            die("network line %d: unexpected column structure: %r" % (lineno, s))
        if not content:
            die("network line %d: empty formula" % lineno)
        classed.append((lineno, content, klass, toks))

    order = ["twobody", "threebody", "cond", "photo"]
    counts = {k: 0 for k in order}
    stage = 0
    for lineno, content, klass, toks in classed:
        ci = order.index(klass)
        if ci < stage:
            die("network line %d: reaction blocks out of order (expected %s): %r"
                % (lineno, " -> ".join(order), content))
        stage = ci
        counts[klass] += 1

    ntwobody, nthreebody = counts["twobody"], counts["threebody"]
    ncldrct, nphoto = counts["cond"], counts["photo"]
    nreact = ntwobody + nthreebody + nphoto

    # Condensation lines "[ gas -> liquid ]" have no reaction position (initialize.c
    # skips them the same way); they define the condensible pairs a cloud scheme acts
    # on, so both species must be variable; a condensed species appears in one pair
    # only, a vapour in at most two (its liquid and, since 2026-11-05, its ice: the
    # water's "[ H2O -> H2O_s ]" beside "[ H2O -> H2O_l ]", docs/adr/0011).
    names = var + fix
    nvar = len(var)
    cond_pairs = []
    for ln, c, k, t in classed:
        if k != "cond":
            continue
        r = parse_reaction(c, name2idx, -1, ln)
        if (len(r["react"]) != 1 or len(r["prod"]) != 1
                or r["react"][0][1] != 1 or r["prod"][0][1] != 1):
            die("network line %d: a condensation line must be '[ gas -> liquid ]' with one "
                "species on each side: %r" % (ln, c))
        g, l = r["react"][0][0], r["prod"][0][0]
        for idx, role in ((g, "vapour"), (l, "liquid")):
            if idx >= nvar:
                die("network line %d: condensation %s %r is a fixed species; a cloud scheme "
                    "must be able to change it, so list it under 'variable species:'"
                    % (ln, role, names[idx]))
        if g == l:
            die("network line %d: condensation line has the same species on both sides: %r" % (ln, c))
        if sum(1 for pg, pl in cond_pairs if g == pg) >= 2:
            die("network line %d: %r condenses in more than two condensation lines (a vapour may "
                "have a liquid and an ice line)" % (ln, names[g]))
        if any(l == pl for pg, pl in cond_pairs):
            die("network line %d: %r is the condensed species of more than one condensation line" % (ln, names[l]))
        cond_pairs.append((g, l))

    # ([cloud] relaxation_species is not looked at here: it is a run input, and which lines it
    # names is decided by the binary, Cloud_Pair_Named in cloud.c, when a run starts. Until
    # 2026-11-18 this script checked the list too, by a rule of its own that differed from the
    # binary's for a network that lists a vapour's ice line before its liquid line.)

    # Reaction position = place in (two-body ++ three-body ++ photo).
    ordered = [(ln, c, k, t) for ln, c, k, t in classed if k != "cond"]
    reactions = []
    for pos, (ln, c, k, t) in enumerate(ordered):
        r = parse_reaction(c, name2idx, pos, ln)
        r["klass"] = k
        if k == "photo":
            first = r["react"][0][0]
            first_name = (var + fix)[first]
            if t[0] != first_name:
                warn("network line %d: photolysis species column %r differs from the first "
                     "reactant %r; the first reactant is what the code uses" % (ln, t[0], first_name))
        reactions.append(r)

    canon = {}
    for r in reactions:
        key = re.sub(r"\s", "", r["str"])
        if key in canon:
            warn("duplicate reaction formula %r (lines %d and %d): it cannot be referenced by "
                 "name in special_reactions.txt" % (r["str"], canon[key], r["line"]))
        canon[key] = r["line"]

    return reactions, cond_pairs, ntwobody, nthreebody, ncldrct, nphoto, nreact


# ------------------------------------------------------------------------------
# 3. Bottom boundary: species with a fixed mixing ratio -> NFIXBOTTOM. Mirrors
#    Read_Boundary of initialize.c: every row names a variable species, once
#    (since 2026-11-18 the model refuses any other row, docs/adr/0018; until then
#    it skipped a row that named no variable species, and this was a warning).
# ------------------------------------------------------------------------------
def read_bottom_vmr(name2idx, nvar):
    seen = []
    for lineno, s in content_lines(BC_FILE):
        name = s.split()[0]
        if name not in name2idx:
            die("%s line %d: %r is not a species of the species list" % (BC_FILE, lineno, name))
        if name2idx[name] >= nvar:
            die("%s line %d: %r is a fixed species; only a variable species can be pinned at the bottom"
                % (BC_FILE, lineno, name))
        if name in seen:
            die("%s line %d: %r is listed twice" % (BC_FILE, lineno, name))
        seen.append(name)
    return len(seen)


# ------------------------------------------------------------------------------
# 3a. Altitude grid ([atmosphere] altitude): whitespace-separated level-centre
#     altitudes in cm and '#' comments, nothing else (Read_Atmosphere of
#     initialize.c reads the same tokens and refuses a file with more or fewer
#     values than NLEVEL, or a non-increasing one). Their number -> NLEVEL: the
#     model's arrays are static, so the grid is a build input (docs/adr/0008).
# ------------------------------------------------------------------------------
def read_altitude():
    toks = tokens(ALT_FILE)
    vals = []
    for tok in toks:
        try:
            vals.append(float(tok))
        except ValueError:
            die("%s: %r is not a number; the altitude file holds whitespace-separated "
                "level-centre altitudes in cm (and '#' comments) and nothing else" % (ALT_FILE, tok))
    if len(vals) < 2:
        die("%s: at least two levels are needed, found %d" % (ALT_FILE, len(vals)))
    for i in range(1, len(vals)):
        if not vals[i] > vals[i-1]:
            die("%s: altitudes must increase: value %d (%g) after %g" % (ALT_FILE, i+1, vals[i], vals[i-1]))
    return len(vals)


# ------------------------------------------------------------------------------
# 3b. Absorber list ([radiation] cross_section_list): whitespace-separated
#     entries, read token by token by Read_Radiation; a '#' starts a comment
#     (since 2026-11-18). A plain entry is an absorber (<SP>/<SP>_cross.csv; the
#     unknown UV absorber Unknown_UV among them), a "rayleigh/<SP>" entry a
#     Rayleigh scatterer (rayleigh/<SP>_scat.txt) and a "mie/<SP>" entry a Mie
#     scatterer (mie/<SP>_scat.txt; the cloud modes V, V2 and V3); the scatterers
#     come last.
#     Every entry must name a species, because its number density builds the
#     optical depth. -> IRAYLEIGH (absorbers) and NCRSAB (absorbers + scatterers);
#     Read_Radiation counts the file again and refuses other counts.
# ------------------------------------------------------------------------------
def read_absorber_list(name2idx):
    toks = tokens(CRS_FILE)
    n_abs = n_ray = 0
    for tok in toks:
        if tok.startswith("rayleigh/") or tok.startswith("mie/"):
            # a scatterer: Rayleigh (rayleigh/<SP>_scat.txt: wavelength, cross section) or, since
            # 2026-10-28, Mie (mie/<SP>_scat.txt: wavelength, scattering cross section, asymmetry
            # factor; the Zhang et al. 2012 case's cloud optics)
            name = tok.split("/", 1)[1]
            n_ray += 1
        else:
            if n_ray:
                die("%s: absorber %r after a rayleigh/ or mie/ entry; the scatterers come last"
                    % (CRS_FILE, tok))
            name = tok
            n_abs += 1
        if name not in name2idx:
            die("%s: %r is not a species of the species list (every entry's number density builds "
                "the optical depth)" % (CRS_FILE, tok))
    if n_abs == 0:
        die("%s: no absorber entries" % CRS_FILE)
    return n_abs + n_ray, n_abs


# ------------------------------------------------------------------------------
# 4. Per-level Jacobian sparsity, in the same order Jacob_Sparsity used: full
#    diagonal always kept; for each reaction mark (row, col) with col a variable
#    reactant and row a variable reactant OR product (even if its net
#    stoichiometry is zero); for each condensation pair mark (liquid, gas) and,
#    against the liquid of EVERY condensation pair, (gas, liquid') and
#    (liquid, liquid'): the slots a cloud scheme's exchange term writes
#    (deriv_jacob.c adds it to the generated block; Scheme 1's term depends on
#    both liquids through the droplet composition); rows then columns
#    ascending.
# ------------------------------------------------------------------------------
def build_sparsity(reactions, cond_pairs, nvar):
    marked = set((m, m) for m in range(nvar))
    for r in reactions:
        rcols = sorted({idx for idx, s in r["react"] if idx < nvar})
        rows = sorted({idx for idx, s in r["react"] + r["prod"] if idx < nvar})
        for a in rows:
            for b in rcols:
                marked.add((a, b))
    for g, l in cond_pairs:
        marked.add((l, g))
        for g2, l2 in cond_pairs:
            marked.add((g, l2))
            marked.add((l, l2))
    slot_of, asub, xa = {}, [], [0] * (nvar + 1)
    count = 0
    for m in range(nvar):
        xa[m] = count
        for n in range(nvar):
            if (m, n) in marked:
                slot_of[(m, n)] = count
                asub.append(n)
                count += 1
    xa[nvar] = count
    diag_slot = [slot_of[(m, m)] for m in range(nvar)]
    return slot_of, xa, asub, diag_slot, count


# ------------------------------------------------------------------------------
# 5. Expression helpers.
# ------------------------------------------------------------------------------
def signed_term(coef, base):
    a = abs(coef)
    sign = "+" if coef >= 0 else "-"
    if a == 1:
        return "%s %s" % (sign, base)
    return "%s %d.0*%s" % (sign, a, base)


def join_terms(parts):
    if not parts:
        return "0.0"
    expr = " ".join(parts)
    return expr[2:] if expr.startswith("+ ") else expr


def rate_expr(reaction, conc, i):
    factors = ["k[%d]" % i]
    for idx, s in reaction["react"]:
        factors.extend([conc(idx)] * s)
    return "*".join(factors)


def net_stoich(reaction):
    rs, ps = {}, {}
    for idx, s in reaction["react"]:
        rs[idx] = rs.get(idx, 0) + s
    for idx, s in reaction["prod"]:
        ps[idx] = ps.get(idx, 0) + s
    return rs, ps


def ydot_lines(reactions, nvar, comment_for):
    terms = {m: [] for m in range(nvar)}
    for i, r in enumerate(reactions):
        rs, ps = net_stoich(r)
        for m in set(rs) | set(ps):
            if m >= nvar:
                continue
            net = ps.get(m, 0) - rs.get(m, 0)
            if net != 0:
                terms[m].append(signed_term(net, "rate[%d]" % i))
    return ["    ydot[%d] = %s;%s" % (m, join_terms(terms[m]), comment_for(m))
            for m in range(nvar)]


def jac_lines(reactions, conc, nvar, slot_of, nnz_lev):
    """J[slot] = d ydot[m] / d y[n], analytic: d/dy_n (k * prod y_f) =
    mult_n * k * prod(remaining factors). No division, so y_n = 0 is safe."""
    slot_terms = {s: [] for s in range(nnz_lev)}
    for i, r in enumerate(reactions):
        factors = []
        for idx, s in r["react"]:
            factors.extend([idx] * s)
        rs, ps = net_stoich(r)
        rcols = sorted({idx for idx in rs if idx < nvar})
        rows = sorted({idx for idx in (set(rs) | set(ps)) if idx < nvar})
        for n in rcols:
            mult_n = factors.count(n)
            remaining = list(factors)
            remaining.remove(n)
            others = "".join("*" + conc(idx) for idx in remaining)
            base = "k[%d]%s" % (i, others)
            for m in rows:
                net = ps.get(m, 0) - rs.get(m, 0)
                if net == 0:
                    continue
                slot_terms[slot_of[(m, n)]].append(signed_term(net * mult_n, base))
    return ["    J[%d] = %s;" % (s, join_terms(slot_terms[s])) for s in range(nnz_lev)]


def fmt_int_array(name, vals, per_line=20):
    out = ["static const int %s[%d] = {" % (name, len(vals))]
    for k in range(0, len(vals), per_line):
        out.append("    " + ",".join("%d" % v for v in vals[k:k + per_line]) + ",")
    out.append("};")
    return "\n".join(out)


# ------------------------------------------------------------------------------
# 6. In-place update of the derived #defines in Parameters.h.
# ------------------------------------------------------------------------------
def update_params_header(values):
    text = open(PARAMS_FILE, encoding="utf-8").read()
    changes = []
    for name, val in values.items():
        pat = re.compile(r"^(#define[ \t]+" + name + r"[ \t]+)(\d+)([ \t]*.*)$", re.M)
        m = pat.search(text)
        if not m:
            die("Parameters.h: no '#define %s <int>' line to update" % name)
        if m.group(2) != str(val):
            changes.append((name, m.group(2), str(val)))
        text = pat.sub(lambda mm: mm.group(1) + str(val) + mm.group(3), text, count=1)
    if changes:
        open(PARAMS_FILE, "w", encoding="utf-8").write(text)
    return changes


# ------------------------------------------------------------------------------
# 7. Orchestrate.
# ------------------------------------------------------------------------------
def main(cfg_path):
    name2idx, var, fix, nvar, nfix, indspcm = read_species()
    reactions, cond_pairs, ntwobody, nthreebody, ncldrct, nphoto, nreact = read_network(name2idx, var, fix)
    nfixbottom = read_bottom_vmr(name2idx, nvar)
    ncrsab, irayleigh = read_absorber_list(name2idx)
    nlevel = read_altitude()
    slot_of, xa, asub, diag_slot, nnz_lev = build_sparsity(reactions, cond_pairs, nvar)
    photo_species = [r["react"][0][0] for r in reactions if r["klass"] == "photo"]

    net_hash = "0x%016x" % fnv1a64(open(SPC_FILE, "rb").read() + open(NET_FILE, "rb").read())

    conc = lambda idx: ("y[%d]" % idx) if idx < nvar else ("cf[%d]" % (idx - nvar))
    comment_for = lambda m: "  // %s" % var[m]

    o = []
    o.append("// ==========================================================================")
    o.append("// network_generated.h  --  GENERATED FILE, DO NOT EDIT BY HAND.")
    o.append("// Produced by tools/gen_snape_kernels.py from the species list, reaction network,")
    o.append("// bottom-VMR file and absorber list named by the run configuration. `make` reruns the")
    o.append("// generator when any of them (or the script) changes; `make generate` forces it.")
    o.append("//")
    o.append("// Explicit, lookup-free assembly of one level's reaction rates, chemistry")
    o.append("// right-hand side and Jacobian block, plus the per-level Jacobian sparsity")
    o.append("// pattern (CSR, rows then")
    o.append("// columns ascending) and the photolysed-species table. The Jacobian is")
    o.append("// analytic: d/dy_n (k * prod y_f) = mult_n * k * prod(remaining), so zero")
    o.append("// concentrations need no special handling. Vertical transport is NOT here;")
    o.append("// deriv_jacob.c adds it and tiles this pattern into the column-wide matrix.")
    o.append("// The condensation pairs (gen_cond_gas/gen_cond_liq) and the slots of the")
    o.append("// cloud scheme's couplings (gen_cond_slot_lg/_gq/_qq) are consumed by cloud.c.")
    o.append("// ==========================================================================")
    o.append("#ifndef NETWORK_GENERATED_H")
    o.append("#define NETWORK_GENERATED_H")
    o.append("")
    o.append("// FNV-1a(64) of the species list || the reaction network file. initialize.c")
    o.append("// re-hashes the same bytes at start-up and aborts on mismatch (stale header).")
    o.append("#define SNAPE_NETWORK_HASH %sULL" % net_hash)
    o.append("// Per-level Jacobian nonzeros (chemistry only).")
    o.append("#define NNZ_LEV %d" % nnz_lev)
    o.append("// Sanity values the includer checks against Parameters.h at compile time.")
    o.append("#define GEN_NVAR %d" % nvar)
    o.append("#define GEN_NFIX %d" % nfix)
    o.append("#define GEN_NREACT %d" % nreact)
    o.append("#define GEN_NPHOTO %d" % nphoto)
    o.append("")
    o.append("// Per-level CSR row pointers (length NVAR+1) and column indices (NNZ_LEV).")
    o.append(fmt_int_array("gen_xa_lev", xa))
    o.append(fmt_int_array("gen_asub_lev", asub))
    o.append("// Slot (0..NNZ_LEV-1) of each species' diagonal entry.")
    o.append(fmt_int_array("gen_diag_slot", diag_slot))
    o.append("// Combined species index (fixed species >= NVAR) of the photolysed reactant of")
    o.append("// each photolysis reaction, in reaction order.")
    o.append(fmt_int_array("gen_photo_species", photo_species))
    o.append("// Condensation pairs from the network's condensation block, in file order:")
    o.append("// variable-species index of the vapour and of its liquid, and the slots the")
    o.append("// cloud scheme's exchange term writes: gen_cond_slot_lg[p] is the (liquid row,")
    o.append("// vapour column) entry of pair p; gen_cond_slot_gq[p*GEN_NCLDRCT + j] and")
    o.append("// gen_cond_slot_qq[p*GEN_NCLDRCT + j] are the (vapour row of p, liquid column")
    o.append("// of j) and (liquid row of p, liquid column of j) entries, for every pair j")
    o.append("// (Scheme 1's term depends on both liquids). A single -1 placeholder when")
    o.append("// the network has none.")
    o.append("#define GEN_NCLDRCT %d" % ncldrct)
    o.append(fmt_int_array("gen_cond_gas", [g for g, l in cond_pairs] or [-1]))
    o.append(fmt_int_array("gen_cond_liq", [l for g, l in cond_pairs] or [-1]))
    o.append(fmt_int_array("gen_cond_slot_lg", [slot_of[(l, g)] for g, l in cond_pairs] or [-1]))
    o.append(fmt_int_array("gen_cond_slot_gq",
                           [slot_of[(g, l2)] for g, l in cond_pairs for g2, l2 in cond_pairs] or [-1]))
    o.append(fmt_int_array("gen_cond_slot_qq",
                           [slot_of[(l, l2)] for g, l in cond_pairs for g2, l2 in cond_pairs] or [-1]))
    o.append("")
    o.append("// --------------------------------------------------------------------------")
    o.append("// Reaction rates for one level: rate[i] = k[i] * product of the reactant")
    o.append("// concentrations of reaction i (cm-3 s-1), in reaction order. k = this level's")
    o.append("// rate coefficients (NREACT), y = variable species (NVAR), cf = fixed species")
    o.append("// (NFIX). rate is ASSIGNED. gen_chem_rhs sums these; the `rates` diagnostic of")
    o.append("// main.c writes them (Budget_Terms in deriv_jacob.c).")
    o.append("// --------------------------------------------------------------------------")
    o.append("static inline void gen_react_rates(")
    o.append("        const double *restrict k,")
    o.append("        const double *restrict y,")
    o.append("        const double *restrict cf,")
    o.append("        double *restrict rate )")
    o.append("{")
    for i, r in enumerate(reactions):
        o.append("    rate[%d] = %s;   // %s" % (i, rate_expr(r, conc, i), r["str"]))
    o.append("}")
    o.append("")
    o.append("// --------------------------------------------------------------------------")
    o.append("// Chemistry RHS for one level: the net of the reaction rates per variable")
    o.append("// species. Same arguments; ydot is ASSIGNED.")
    o.append("// --------------------------------------------------------------------------")
    o.append("static inline void gen_chem_rhs(")
    o.append("        const double *restrict k,")
    o.append("        const double *restrict y,")
    o.append("        const double *restrict cf,")
    o.append("        double *restrict ydot )")
    o.append("{")
    o.append("    double rate[%d];" % nreact)
    o.append("    gen_react_rates( k, y, cf, rate );")
    o.append("")
    o.extend(ydot_lines(reactions, nvar, comment_for))
    o.append("}")
    o.append("")
    o.append("// --------------------------------------------------------------------------")
    o.append("// Chemistry Jacobian block for one level: J[slot] = d ydot[row]/d y[col] in")
    o.append("// the gen_xa_lev/gen_asub_lev slot order. Every slot is ASSIGNED.")
    o.append("// --------------------------------------------------------------------------")
    o.append("static inline void gen_chem_jac(")
    o.append("        const double *restrict k,")
    o.append("        const double *restrict y,")
    o.append("        const double *restrict cf,")
    o.append("        double *restrict J )")
    o.append("{")
    o.extend(jac_lines(reactions, conc, nvar, slot_of, nnz_lev))
    o.append("}")
    o.append("")
    o.append("#endif // NETWORK_GENERATED_H")
    o.append("")
    content = "\n".join(o)

    old = open(OUT_FILE, encoding="utf-8").read() if os.path.exists(OUT_FILE) else None
    if old != content:
        # Write only on change: the Makefile runs this script on every build and relinks the
        # binary only when the header's mtime moves.
        open(OUT_FILE, "w", encoding="utf-8").write(content)

    param_changes = update_params_header({
        "NVAR": nvar, "NFIX": nfix, "INDSPCM": indspcm,
        "NTWOBODY": ntwobody, "NTHREEBODY": nthreebody, "NPHOTO": nphoto,
        "NREACT": nreact, "NCLDRCT": ncldrct, "NFIXBOTTOM": nfixbottom,
        "NCRSAB": ncrsab, "IRAYLEIGH": irayleigh, "NLEVEL": nlevel,
    })

    # Buffer widths are NOT auto-managed; warn if a name outgrows them.
    pt = open(PARAMS_FILE, encoding="utf-8").read()
    for macro, items, label in (("MLSPCNM", var + fix, "species name"),
                                ("MLRCTNM", [r["str"] for r in reactions], "reaction formula")):
        mm = re.search(r"#define[ \t]+" + macro + r"[ \t]+(\d+)", pt)
        if mm:
            need = max(len(x) for x in items) + 1
            if need > int(mm.group(1)):
                warn("longest %s needs %d chars but %s=%s; widen it in Parameters.h"
                     % (label, need, macro, mm.group(1)))

    sys.stderr.write(
        "gen_snape_kernels: NVAR=%d NFIX=%d INDSPCM=%d | NTWOBODY=%d NTHREEBODY=%d NPHOTO=%d "
        "NCLDRCT=%d NREACT=%d | NFIXBOTTOM=%d | NCRSAB=%d IRAYLEIGH=%d | NLEVEL=%d | NNZ_LEV=%d\n"
        % (nvar, nfix, indspcm, ntwobody, nthreebody, nphoto, ncldrct, nreact, nfixbottom,
           ncrsab, irayleigh, nlevel, nnz_lev))
    sys.stderr.write("gen_snape_kernels: %s %s; network hash = %s (configuration %s)\n"
                     % ("unchanged" if old == content else "updated",
                        os.path.relpath(OUT_FILE, ROOT), net_hash, cfg_path))
    if cond_pairs:
        sys.stderr.write("gen_snape_kernels: condensation pairs: %s\n"
                         % ", ".join("%s -> %s" % (var[g], var[l]) for g, l in cond_pairs))
    if param_changes:
        for name, old_v, new_v in param_changes:
            sys.stderr.write("gen_snape_kernels: Parameters.h  #define %s  %s -> %s\n"
                             % (name, old_v, new_v))
    else:
        sys.stderr.write("gen_snape_kernels: Parameters.h #defines already in sync.\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Generate src/headers/network_generated.h from the build inputs named by a run configuration.")
    ap.add_argument("--config", default=CONFIG_FILE, metavar="PATH",
                    help="run configuration (default: %(default)s)")
    ap.add_argument("--config-reader", default=CONFIG_READER, metavar="PATH",
                    help="the model's configuration reader as a program, built from src/config.c by "
                         "the Makefile (default: %(default)s)")
    ap.add_argument("--print-inputs", action="store_true",
                    help="print the resolved species_names, reactions, bottom_vmr, "
                         "cross_section_list and altitude paths and exit")
    args = ap.parse_args()
    cfg_path = load_config(args.config, args.config_reader)
    if args.print_inputs:
        print(SPC_FILE)
        print(NET_FILE)
        print(BC_FILE)
        print(CRS_FILE)
        print(ALT_FILE)
        sys.exit(0)
    main(cfg_path)
