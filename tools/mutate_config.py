#!/usr/bin/env python3
"""Does tools/test_config.c notice when the run-configuration reader is wrong?

Each entry of MUTANTS is one deliberate error in src/config.c: in the syntax it accepts (comments,
blanks, sections), in the schema (a missing key, a key twice, a key of another section), in a
value rule, in the resolution of paths, in the file checks or in what Parse_Config must leave
alone. For every one the driver (tools/mutation.py) compiles the test against a copy of the file
with the single change and runs it, exactly as `make test` does; the test must fail. Nothing in
the tree is written.

    uv run --no-project python -I tools/mutate_config.py
    uv run --no-project python -I tools/mutate_config.py --only comment-inside --keep

Written on 2026-11-18, when src/config.c became the one reader of a run configuration (docs/adr/0003
amended). Not part of `make test`. Keep the list in step with src/config.c: an entry whose text is
no longer found exactly once is reported.
"""
import os
import sys

sys.dont_write_bytecode = True                     # no tools/__pycache__ in the tree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mutation  # noqa: E402

C = "src/config.c"

MUTANTS = [
    # ---- the syntax
    dict(name="comment-semicolon", file=C, what="a ';' does not start a comment",
         old="if ( (*p=='#' || *p==';') && (p==s || p[-1]==' ' || p[-1]=='\\t') ) { *p = '\\0'; return; }",
         new="if ( (*p=='#') && (p==s || p[-1]==' ' || p[-1]=='\\t') ) { *p = '\\0'; return; }"),
    dict(name="comment-inside", file=C, what="a '#' starts a comment in the middle of a word",
         old="if ( (*p=='#' || *p==';') && (p==s || p[-1]==' ' || p[-1]=='\\t') ) { *p = '\\0'; return; }",
         new="if ( (*p=='#' || *p==';') ) { *p = '\\0'; return; }"),
    dict(name="comment-tab", file=C, what="a comment after a tab is part of the value",
         old="if ( (*p=='#' || *p==';') && (p==s || p[-1]==' ' || p[-1]=='\\t') ) { *p = '\\0'; return; }",
         new="if ( (*p=='#' || *p==';') && (p==s || p[-1]==' ') ) { *p = '\\0'; return; }"),
    dict(name="trim-end", file=C, what="blanks at the end of a value are kept",
         old="    while ( n > 0 && (s[n-1]==' ' || s[n-1]=='\\t' || s[n-1]=='\\n' || s[n-1]=='\\r') ) s[--n] = '\\0';",
         new="    while ( n > 0 && (s[n-1]=='\\n' || s[n-1]=='\\r') ) s[--n] = '\\0';"),
    dict(name="header-text", file=C, what="text after a section header is ignored",
         old="            if ( end == NULL || *trim(end+1) != '\\0' )", new="            if ( end == NULL )"),
    dict(name="unknown-section", file=C, what="a section that is none is accepted",
         old="            if ( !section_known(name) )\n                cfg_fatal(cfg->file, lineno, \"unknown section [%s]\", name, \"\");\n", new=""),
    dict(name="key-before-section", file=C, what="a key before any section is not told as such",
         old="        if ( section[0] == '\\0' )\n            cfg_fatal(cfg->file, lineno, \"key '%s' before any [section] header\", key, \"\");\n", new=""),
    dict(name="line-long", file=C, what="a line longer than the buffer is read in pieces",
         old="        if ( strchr(line, '\\n') == NULL && !feof(fp) )\n            cfg_fatal(cfg->file, lineno, \"line longer than %s characters\", \"4096\", \"\");\n", new=""),
    # ---- the schema
    dict(name="section-of-key", file=C, what="a key is accepted in any section",
         old="if ( strcmp(schema[i].section, section)==0 && strcmp(schema[i].key, key)==0 ) { k = &schema[i]; break; }",
         new="if ( strcmp(schema[i].key, key)==0 ) { k = &schema[i]; break; }"),
    dict(name="duplicate", file=C, what="a key given twice is accepted (the last value wins)",
         old="        if ( k->lineno != 0 )\n            cfg_fatal(cfg->file, lineno, \"duplicate key '%s' in section [%s]\", key, section);\n", new=""),
    dict(name="missing", file=C, what="a key that is left out is not missed",
         old="        if ( schema[i].lineno == 0 ) {\n            printf(\"\\nFATAL: %s: missing key", new="        if ( 0 ) {\n            printf(\"\\nFATAL: %s: missing key"),
    dict(name="empty-value", file=C, what="a key without a value is not told as such",
         old="        if ( *value == '\\0' )\n            cfg_fatal(cfg->file, lineno, \"empty value for '%s' in section [%s]\", key, section);\n", new=""),
    # ---- the values
    dict(name="switch", file=C, what="any value of a switch but 0 counts as 1",
         old="            else if ( strcmp(value, \"1\")==0 ) *dst = 1;\n            else cfg_fatal(cfg->file, lineno, \"'%s' must be 0 or 1, got '%s'\", key, value);",
         new="            else *dst = 1;"),
    dict(name="scheme-none", file=C, what="scheme = none is read as Scheme 0",
         old="if      ( strcmp(value, \"none\")==0 ) *dst = CLOUD_SCHEME_NONE;", new="if      ( strcmp(value, \"none\")==0 ) *dst = 0;"),
    dict(name="scheme-other", file=C, what="any other cloud scheme is read as Scheme 1",
         old="            else if ( strcmp(value, \"1\")==0 )    *dst = 1;\n            else cfg_fatal(cfg->file, lineno, \"'%s' must be none, 0 or 1, got '%s'\", key, value);",
         new="            else *dst = 1;"),
    dict(name="rate-zero", file=C, what="a relaxation rate of zero is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst <= 0.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 )"),
    dict(name="rate-text", file=C, what="text after the relaxation rate is ignored",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst <= 0.0 )", new="if ( end == value || !isfinite(*dst) || *dst <= 0.0 )"),
    dict(name="angle-90", file=C, what="a slant angle of 90 degrees is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst >= 90.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 90.0 )"),
    dict(name="angle-nan", file=C, what="a slant angle that is not a finite number is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst >= 90.0 )", new="if ( *end != '\\0' || *dst < 0.0 || *dst >= 90.0 )"),
    dict(name="factor-zero", file=C, what="a diurnal factor of zero is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst <= 0.0 || *dst > 1.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 1.0 )"),
    dict(name="factor-high", file=C, what="a diurnal factor above one is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst <= 0.0 || *dst > 1.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst <= 0.0 )"),
    dict(name="albedo-high", file=C, what="a bottom albedo up to two is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 1.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 2.0 )"),
    dict(name="albedo-low", file=C, what="a negative bottom albedo is accepted",
         old="if ( *end != '\\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 1.0 )", new="if ( *end != '\\0' || !isfinite(*dst) || *dst > 1.0 )"),
    # ---- the paths
    dict(name="path-relative", file=C, what="a relative path is left relative to the working directory",
         old=": snprintf(dst, CFG_PATH_MAX, \"%s/%s\", cfg->dir, value);", new=": snprintf(dst, CFG_PATH_MAX, \"%s\", value);"),
    dict(name="path-absolute", file=C, what="an absolute path gets the configuration's directory in front",
         old="int n = ( value[0] == '/' ) ? snprintf(dst, CFG_PATH_MAX, \"%s\", value)", new="int n = ( 0 ) ? snprintf(dst, CFG_PATH_MAX, \"%s\", value)"),
    dict(name="path-long", file=C, what="a path that does not fit is cut off",
         old="            if ( n < 0 || n >= CFG_PATH_MAX )\n                cfg_fatal(cfg->file, lineno, \"resolved path for '%s' is too long\", key, \"\");\n", new="            (void)n;\n"),
    dict(name="config-dir", file=C, what="the configuration's directory keeps the file's name",
         old="        if ( slash == cfg->dir ) slash[1] = '\\0'; else *slash = '\\0';", new="        (void)slash;"),
    # ---- the files, and what the parse must leave alone
    dict(name="file-check", file=C, what="an input file that is not there is accepted",
         old="            if ( t == NULL ) {\n                printf(\"\\nFATAL: %s line %d: [%s] %s = %s: %s\\n\",",
         new="            if ( t == NULL ) { continue; }\n            if ( 0 ) {\n                printf(\"\\nFATAL: %s line %d: [%s] %s = %s: %s\\n\","),
    dict(name="dir-check", file=C, what="an input directory that is none is accepted",
         old="        } else if ( schema[i].kind == K_DIR_IN ) {\n            if ( !is_dir(p) ) {", new="        } else if ( schema[i].kind == K_DIR_IN ) {\n            if ( 0 ) {"),
    dict(name="no-output-dir", file=C, what="the output directory is not created",
         old="            mkdir_p(p);\n", new=""),
    dict(name="parse-creates", file=C, what="Parse_Config creates the output directory",
         old="    /* (A rule that ties two keys together belongs here. The working model has none.) */",
         new="    mkdir_p(cfg->output_dir);"),
    dict(name="parse-checks", file=C, what="Parse_Config checks the input files",
         old="    /* (A rule that ties two keys together belongs here. The working model has none.) */",
         new="    { FILE *t = fopen(cfg->species_names, \"r\"); if ( t == NULL ) { printf(\"\\nFATAL: %s\\n\", cfg->species_names); exit(EXIT_FAILURE); } fclose(t); }"),
    # ---- the printout
    dict(name="print-number", file=C, what="Print_Config prints the numbers with one decimal",
         old="            printf(\"  %-12s %-20s = %g\\n\", sec, schema[i].key, *(const double*)((const char*)cfg + schema[i].off));",
         new="            printf(\"  %-12s %-20s = %.1f\\n\", sec, schema[i].key, *(const double*)((const char*)cfg + schema[i].off));"),
    dict(name="print-none", file=C, what="Print_Config prints scheme = none as a number",
         old="            if ( v == CLOUD_SCHEME_NONE ) printf(", new="            if ( 0 ) printf("),
]


def build_helper(tree, cc):
    """The helper of the build, compiled from the tree's own sources into the temporary directory;
    the test is handed its path, as `make test` hands it tools/build_inputs."""
    exe = os.path.join(os.environ["TMPDIR"], "build_inputs")
    rc, out = mutation.call([cc, "-I" + os.path.join(tree, "src"), "-o", exe, os.path.join(tree, "tools", "build_inputs.c"),
                             os.path.join(tree, "src", "config.c"), "-lm"], tree, 120)
    if rc != 0:
        sys.exit("cannot build tools/build_inputs.c:\n" + out)
    return [exe]


if __name__ == "__main__":
    mutation.run(__doc__, "test_config", ["tools/test_config.c", C], MUTANTS, flags=["-O1"], prepare=build_helper, timeout=60)
