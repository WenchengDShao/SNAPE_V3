/* Standalone test of the run-configuration reader (src/config.c, headers/config.h; docs/adr/0003
 * as amended on 2026-11-18, when that file became the one reader of a configuration and the
 * kernel generator lost its own). No MKL, no model input.
 *
 *     tools/test_config [tools/build_inputs]      (make test hands it the helper it has built)
 *
 * The test writes configurations into a temporary directory ($TMPDIR or /tmp) with the files and
 * directories they name, and checks:
 *   1. a sound configuration: every key's value where it belongs; paths resolved against the
 *      configuration's own directory, an absolute path left alone; comments ('#' and ';', on a
 *      line of their own or after a value and a blank) and blanks; the bounds of the numbers;
 *      Parse_Config opens nothing but the configuration and creates nothing, Check_Config_Files
 *      creates the output directory, Read_Config is the two; Print_Config prints every key;
 *   2. EVERY REFUSAL, each in a child process that must end with EXIT_FAILURE and a message that
 *      says FATAL and names the defect: the syntax (sections, keys, values), each of the 23 keys
 *      left out in turn, a key twice, a key that is none, each number outside its range, each
 *      input file that is not there, a directory that is a file, an output directory that cannot
 *      be made;
 *   3. the helper the build uses, when its path is given: for a sound configuration it prints
 *      the five build inputs and creates no output directory even when the input files are not
 *      there; for a defective one it ends with a failure status and the reader's message.
 * tools/mutate_config.py puts deliberate errors into src/config.c and requires this test to fail.
 *
 * The table of keys below is the test's own statement of the schema (the user guide's section
 * 4): a key added to config.c without a row here fails check 2, because a configuration that
 * lacks it is then refused where the test expects it to be read.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>
#include <string.h>
#include <math.h>

#include "headers/config.h"

#include "test_support.h"

enum { T_FILE, T_DIRIN, T_DIROUT, T_BOOL, T_SCHEME, T_NUMBER, T_TEXT };
typedef struct { const char *sec, *key; int kind; size_t off; const char *value; } Key;

/* the 23 keys with the values of the sound configuration (paths relative to the configuration) */
static const Key keys[] = {
    { "network",    "species_names",      T_FILE,   offsetof(RunConfig, species_names),      "f/species.txt" },
    { "network",    "reactions",          T_FILE,   offsetof(RunConfig, reactions),          "f/network.txt" },
    { "network",    "special_reactions",  T_FILE,   offsetof(RunConfig, special_reactions),  "f/special.txt" },
    { "atmosphere", "altitude",           T_FILE,   offsetof(RunConfig, altitude),           "f/altitude.txt" },
    { "atmosphere", "profile",            T_FILE,   offsetof(RunConfig, profile),            "f/profile.txt" },
    { "atmosphere", "initial_state",      T_FILE,   offsetof(RunConfig, initial_state),      "f/state.csv" },
    { "boundary",   "top_flux",           T_FILE,   offsetof(RunConfig, top_flux),           "f/top.txt" },
    { "boundary",   "bottom_flux",        T_FILE,   offsetof(RunConfig, bottom_flux),        "f/bottom.txt" },
    { "boundary",   "bottom_vmr",         T_FILE,   offsetof(RunConfig, bottom_vmr),         "f/vmr.txt" },
    { "radiation",  "stellar_flux",       T_FILE,   offsetof(RunConfig, stellar_flux),       "f/flux.txt" },
    { "radiation",  "cross_section_list", T_FILE,   offsetof(RunConfig, cross_section_list), "f/list.txt" },
    { "radiation",  "cross_section_dir",  T_DIRIN,  offsetof(RunConfig, cross_section_dir),  "d/xs" },
    { "radiation",  "slant_angle",        T_NUMBER, offsetof(RunConfig, slant_angle),        "63.5" },
    { "radiation",  "diurnal_factor",     T_NUMBER, offsetof(RunConfig, diurnal_factor),     "0.5" },
    { "radiation",  "bottom_albedo",      T_NUMBER, offsetof(RunConfig, bottom_albedo),      "0.25" },
    { "output",     "dir",                T_DIROUT, offsetof(RunConfig, output_dir),         "out/of/a/run" },
    { "run",        "reset_time_elapsed", T_BOOL,   offsetof(RunConfig, reset_time_elapsed), "1" },
    { "cloud",      "scheme",             T_SCHEME, offsetof(RunConfig, cloud_scheme),       "1" },
    { "cloud",      "svp",                T_FILE,   offsetof(RunConfig, svp),                "f/svp.txt" },
    { "cloud",      "relaxation_rate",    T_NUMBER, offsetof(RunConfig, cloud_rate),         "2.5" },
    { "cloud",      "relaxation_species", T_TEXT,   offsetof(RunConfig, relaxation_species), "S2,  S   H2O_s" },
    { "cloud",      "ccn",                T_FILE,   offsetof(RunConfig, ccn),                "f/ccn.txt" },
    { "cloud",      "solution_dir",       T_DIRIN,  offsetof(RunConfig, solution_dir),       "d/sol" },
};
#define NKEYS ((int)(sizeof(keys)/sizeof(keys[0])))

/* A configuration: the sound one with the value of key `which` replaced by `value` (NULL: the
 * key left out), and `extra` put after the header of section `extra_sec` (NULL: nowhere). */
static char *cfg_text(int which, const char *value, const char *extra_sec, const char *extra)
{
    Buf b = {0};
    const char *sec = "";
    int i;
    buf_add(&b, "# a run configuration written by tools/test_config.c\n; a comment that starts with a semicolon\n\n");
    for ( i=0;i<NKEYS;++i ) {
        if ( strcmp(sec, keys[i].sec) != 0 ) {
            sec = keys[i].sec;
            buf_add(&b, "\n  [ %s ]   # a comment after a section header\n", sec);
            if ( extra_sec != NULL && strcmp(extra_sec, sec) == 0 ) buf_add(&b, "%s\n", extra);
        }
        if ( i == which && value == NULL ) continue;
        buf_add(&b, "%s%s = %s%s\n", i % 3 == 0 ? "   " : "", keys[i].key, i == which ? value : keys[i].value,
                i % 4 == 1 ? "   # a comment after a value" : i % 4 == 2 ? "\t; and one with a semicolon" : "");
    }
    return b.s;
}
static int key_index(const char *sec, const char *key)
{
    int i;
    for ( i=0;i<NKEYS;++i ) if ( strcmp(keys[i].sec, sec) == 0 && strcmp(keys[i].key, key) == 0 ) return i;
    printf("FAIL: the test has no key [%s] %s\n", sec, key);
    exit(1);
}

static const char *cfg_file;        /* the configuration a call reads */
static RunConfig out_cfg;
static void call_parse(void) { Parse_Config(cfg_file, &out_cfg); }
static void call_read(void)  { Read_Config(cfg_file, &out_cfg); }
static void call_print(void) { Read_Config(cfg_file, &out_cfg); Print_Config(&out_cfg); }

static int is_directory(const char *path) { struct stat st; return stat(path, &st) == 0 && S_ISDIR(st.st_mode); }
static int exists(const char *path)       { struct stat st; return stat(path, &st) == 0; }
static void remove_out(void)
{
    rmdir(tmp("out/of/a/run")); rmdir(tmp("out/of/a")); rmdir(tmp("out/of")); rmdir(tmp("out"));
}

/* the same with the configuration holding `text` */
static void try_cfg(const char *text, void (*fn)(void), const char *what, const char *phrase)
{
    spit(cfg_file, text);
    expect(fn, what, phrase);
}

/* ========================================================================================
 * 1. A sound configuration
 * ======================================================================================== */
static void test_sound(void)
{
    static RunConfig c;
    char want[CFG_PATH_MAX + 64], abs_path[1400];
    int i;

    spit(cfg_file, cfg_text(-1, NULL, NULL, NULL));
    remove_out();
    Parse_Config(cfg_file, &c);
    CHECK(strcmp(c.file, cfg_file) == 0 && strcmp(c.dir, tmpdir) == 0, "the configuration's own path and directory: '%s' and '%s'", c.file, c.dir);
    for ( i=0;i<NKEYS;++i ) {
        const char *p = (const char*)&c + keys[i].off;
        switch ( keys[i].kind ) {
            case T_FILE: case T_DIRIN: case T_DIROUT:
                snprintf(want, sizeof(want), "%s/%s", tmpdir, keys[i].value);
                CHECK(strcmp(p, want) == 0, "[%s] %s = %s resolved to '%s', against the configuration's directory it is '%s'", keys[i].sec, keys[i].key, keys[i].value, p, want);
                break;
            case T_TEXT:
                CHECK(strcmp(p, keys[i].value) == 0, "[%s] %s kept as '%s', the file has '%s'", keys[i].sec, keys[i].key, p, keys[i].value);
                break;
            case T_NUMBER:
                CHECK(*(const double*)p == strtod(keys[i].value, NULL), "[%s] %s = %s read as %.17g", keys[i].sec, keys[i].key, keys[i].value, *(const double*)p);
                break;
            default:
                CHECK(*(const int*)p == atoi(keys[i].value), "[%s] %s = %s read as %d", keys[i].sec, keys[i].key, keys[i].value, *(const int*)p);
        }
    }
    /* Parse_Config creates nothing; Check_Config_Files creates the output directory; Read_Config is the two */
    CHECK(!exists(tmp("out")), "Parse_Config created the output directory (the build must be able to ask without leaving anything)");
    Check_Config_Files(&c);
    CHECK(is_directory(tmp("out/of/a/run")), "Check_Config_Files did not create the output directory with its parents");
    remove_out();
    Read_Config(cfg_file, &c);
    CHECK(is_directory(tmp("out/of/a/run")), "Read_Config did not create the output directory");
    /* Parse_Config opens nothing but the configuration: it reads one whose inputs are not there */
    spit(cfg_file, cfg_text(key_index("network", "species_names"), "f/no_such_file.txt", NULL, NULL));
    remove_out();
    expect(call_parse, "Parse_Config on a configuration that names a file that is not there", NULL);
    CHECK(!exists(tmp("out")), "Parse_Config created the output directory");

    /* an absolute path is left alone; a relative one does not depend on the working directory */
    snprintf(abs_path, sizeof(abs_path), "%s/f/svp.txt", tmpdir);
    spit(cfg_file, cfg_text(key_index("cloud", "svp"), abs_path, NULL, NULL));
    Parse_Config(cfg_file, &c);
    CHECK(strcmp(c.svp, abs_path) == 0, "an absolute path was changed: '%s'", c.svp);
    /* the values a key may take: the cloud scheme, the switch, the bounds of the numbers */
    {
        static const struct { const char *sec, *key, *value; double num; int is_int; } v[] = {
            { "cloud", "scheme", "none", CLOUD_SCHEME_NONE, 1 }, { "cloud", "scheme", "0", 0, 1 }, { "cloud", "scheme", "1", 1, 1 },
            { "run", "reset_time_elapsed", "0", 0, 1 }, { "run", "reset_time_elapsed", "1", 1, 1 },
            { "radiation", "slant_angle", "0", 0.0, 0 }, { "radiation", "slant_angle", "89.999", 89.999, 0 }, { "radiation", "slant_angle", "6.3e1", 63.0, 0 },
            { "radiation", "diurnal_factor", "1", 1.0, 0 }, { "radiation", "diurnal_factor", "1e-3", 1.0e-3, 0 },
            { "radiation", "bottom_albedo", "0", 0.0, 0 }, { "radiation", "bottom_albedo", "1.0", 1.0, 0 },
            { "cloud", "relaxation_rate", "1e-9", 1.0e-9, 0 }, { "cloud", "relaxation_rate", "+3", 3.0, 0 },
        };
        for ( i=0;i<(int)(sizeof(v)/sizeof(v[0]));++i ) {
            const int k = key_index(v[i].sec, v[i].key);
            const char *p = (const char*)&c + keys[k].off;
            spit(cfg_file, cfg_text(k, v[i].value, NULL, NULL));
            Parse_Config(cfg_file, &c);
            if ( v[i].is_int ) CHECK(*(const int*)p == (int)v[i].num, "[%s] %s = %s read as %d", v[i].sec, v[i].key, v[i].value, *(const int*)p);
            else               CHECK(*(const double*)p == v[i].num, "[%s] %s = %s read as %.17g", v[i].sec, v[i].key, v[i].value, *(const double*)p);
        }
    }
    /* a '#' that no blank precedes is part of the value; a value may hold blanks and '=' */
    {
        const int k = key_index("cloud", "relaxation_species");
        spit(cfg_file, cfg_text(k, "a#b ;c  =d   # the comment", NULL, NULL));
        Parse_Config(cfg_file, &c);
        CHECK(strcmp(c.relaxation_species, "a#b") == 0, "a value with '#' inside a word and a comment after a blank was read as '%s'", c.relaxation_species);
        spit(cfg_file, cfg_text(k, "x = y=z", NULL, NULL));
        Parse_Config(cfg_file, &c);
        CHECK(strcmp(c.relaxation_species, "x = y=z") == 0, "a value with '=' in it was read as '%s'", c.relaxation_species);
    }
    /* Print_Config prints every key with its value */
    spit(cfg_file, cfg_text(-1, NULL, NULL, NULL));
    expect(call_print, "Print_Config on the sound configuration", NULL);
    for ( i=0;i<NKEYS;++i ) {
        char line[CFG_PATH_MAX + 128], sec[64];
        snprintf(sec, sizeof(sec), "[%s]", keys[i].sec);
        if ( keys[i].kind == T_FILE || keys[i].kind == T_DIRIN || keys[i].kind == T_DIROUT ) snprintf(line, sizeof(line), "  %-12s %-20s = %s/%s\n", sec, keys[i].key, tmpdir, keys[i].value);
        else if ( keys[i].kind == T_NUMBER ) snprintf(line, sizeof(line), "  %-12s %-20s = %g\n", sec, keys[i].key, strtod(keys[i].value, NULL));
        else snprintf(line, sizeof(line), "  %-12s %-20s = %s\n", sec, keys[i].key, keys[i].value);
        CHECK(strstr(child_out, line) != NULL, "Print_Config does not print the line '%.*s'", (int)strlen(line) - 1, line);
    }
    {
        const int k = key_index("cloud", "scheme");
        spit(cfg_file, cfg_text(k, "none", NULL, NULL));
        expect(call_print, "Print_Config with scheme = none", NULL);
        CHECK(strstr(child_out, "scheme               = none\n") != NULL, "Print_Config does not print 'scheme = none'");
    }
    printf("test_config: 1. a sound configuration: the %d keys where they belong, paths against the configuration's directory, comments and "
           "blanks, the values a key may take; Parse_Config creates nothing and opens no input, Check_Config_Files makes the output "
           "directory; Print_Config prints every key\n", NKEYS);
}

/* ========================================================================================
 * 2. Every refusal
 * ======================================================================================== */
static void test_refusals(void)
{
    char what[256], phrase[2048], long_text[6000];
    int i, n0 = nrefused;
    Buf b = {0};

    /* the file itself */
    {
        const char *keep = cfg_file;
        cfg_file = tmp("no_such_config.ini");
        expect(call_parse, "a configuration that is not there", "cannot open run configuration");
        cfg_file = keep;
    }
    /* the syntax */
    try_cfg(cfg_text(-1, NULL, "run", "[run"), call_parse, "a section header without its bracket", "malformed section header");
    try_cfg(cfg_text(-1, NULL, "run", "[run] text"), call_parse, "text after a section header", "malformed section header");
    try_cfg(cfg_text(-1, NULL, "run", "[runs]"), call_parse, "a section that is none", "unknown section [runs]");
    try_cfg(cfg_text(-1, NULL, "run", "just some words"), call_parse, "a line that is neither a section nor key = value", "expected 'key = value'");
    try_cfg(cfg_text(-1, NULL, "run", " = 3"), call_parse, "a value without a key", "empty key");
    try_cfg(cfg_text(-1, NULL, "run", "speed = 3"), call_parse, "a key that is none", "unknown key 'speed' in section [run]");
    try_cfg(cfg_text(-1, NULL, "run", "scheme = 1"), call_parse, "a key of another section", "unknown key 'scheme' in section [run]");
    try_cfg(cfg_text(-1, NULL, "run", "reset_time_elapsed = 0"), call_parse, "a key twice", "duplicate key 'reset_time_elapsed'");
    try_cfg(cfg_text(key_index("run", "reset_time_elapsed"), "", NULL, NULL), call_parse, "a key without a value", "empty value for 'reset_time_elapsed'");
    try_cfg(cfg_text(key_index("run", "reset_time_elapsed"), "   # only a comment", NULL, NULL), call_parse, "a key whose value is a comment", "empty value for 'reset_time_elapsed'");
    b.len = 0; buf_add(&b, "reset_time_elapsed = 1\n%s", cfg_text(-1, NULL, NULL, NULL));
    try_cfg(b.s, call_parse, "a key before any section", "before any [section] header");
    try_cfg(edit(cfg_text(-1, NULL, NULL, NULL), "slant_angle", "Slant_Angle"), call_parse, "a key in other letters", "unknown key 'Slant_Angle'");
    memset(long_text, 'x', sizeof(long_text) - 1); long_text[sizeof(long_text)-1] = '\0'; memcpy(long_text, "# ", 2);
    try_cfg(cfg_text(-1, NULL, "run", long_text), call_parse, "a line longer than the reader's buffer", "line longer than");
    long_text[4200] = '\0'; memcpy(long_text, "f/", 2);
    try_cfg(cfg_text(key_index("cloud", "svp"), long_text, NULL, NULL), call_parse, "a path that does not fit", "is too long");
    /* every key left out in turn */
    for ( i=0;i<NKEYS;++i ) {
        snprintf(what, sizeof(what), "a configuration without [%s] %s", keys[i].sec, keys[i].key);
        snprintf(phrase, sizeof(phrase), "missing key '%s' in section [%s]", keys[i].key, keys[i].sec);
        try_cfg(cfg_text(i, NULL, NULL, NULL), call_parse, what, phrase);
    }
    /* the values */
    {
        static const struct { const char *sec, *key, *value, *phrase; } v[] = {
            { "run", "reset_time_elapsed", "2", "must be 0 or 1" }, { "run", "reset_time_elapsed", "yes", "must be 0 or 1" },
            { "cloud", "scheme", "2", "must be none, 0 or 1" }, { "cloud", "scheme", "None", "must be none, 0 or 1" },
            { "cloud", "relaxation_rate", "0", "must be a positive number" }, { "cloud", "relaxation_rate", "-1", "must be a positive number" },
            { "cloud", "relaxation_rate", "fast", "must be a positive number" }, { "cloud", "relaxation_rate", "1 s-1", "must be a positive number" },
            { "cloud", "relaxation_rate", "nan", "must be a positive number" }, { "cloud", "relaxation_rate", "inf", "must be a positive number" },
            { "radiation", "slant_angle", "90", "in [0, 90)" }, { "radiation", "slant_angle", "-0.5", "in [0, 90)" },
            { "radiation", "slant_angle", "steep", "in [0, 90)" }, { "radiation", "slant_angle", "nan", "in [0, 90)" },
            { "radiation", "diurnal_factor", "0", "in (0, 1]" }, { "radiation", "diurnal_factor", "1.0001", "in (0, 1]" },
            { "radiation", "diurnal_factor", "half", "in (0, 1]" },
            { "radiation", "bottom_albedo", "-0.1", "in [0, 1]" }, { "radiation", "bottom_albedo", "1.1", "in [0, 1]" },
            { "radiation", "bottom_albedo", "black", "in [0, 1]" }, { "radiation", "bottom_albedo", "0.5x", "in [0, 1]" },
        };
        for ( i=0;i<(int)(sizeof(v)/sizeof(v[0]));++i ) {
            snprintf(what, sizeof(what), "[%s] %s = %s", v[i].sec, v[i].key, v[i].value);
            try_cfg(cfg_text(key_index(v[i].sec, v[i].key), v[i].value, NULL, NULL), call_parse, what, v[i].phrase);
        }
    }
    /* the files: each input file that is not there, a directory that is a file or is not there,
     * an output directory that cannot be made. Parse_Config accepts all of them (checked above
     * for one); Read_Config must not */
    for ( i=0;i<NKEYS;++i ) {
        if ( keys[i].kind == T_FILE ) {
            snprintf(what, sizeof(what), "[%s] %s naming a file that is not there", keys[i].sec, keys[i].key);
            snprintf(phrase, sizeof(phrase), "[%s] %s = %s/f/not_there.txt: ", keys[i].sec, keys[i].key, tmpdir);
            try_cfg(cfg_text(i, "f/not_there.txt", NULL, NULL), call_read, what, phrase);
        } else if ( keys[i].kind == T_DIRIN ) {
            snprintf(what, sizeof(what), "[%s] %s naming a file", keys[i].sec, keys[i].key);
            try_cfg(cfg_text(i, "f/svp.txt", NULL, NULL), call_read, what, "not a directory");
            snprintf(what, sizeof(what), "[%s] %s naming nothing", keys[i].sec, keys[i].key);
            try_cfg(cfg_text(i, "d/not_there", NULL, NULL), call_read, what, "not a directory");
        } else if ( keys[i].kind == T_DIROUT ) {
            try_cfg(cfg_text(i, "f/svp.txt/out", NULL, NULL), call_read, "an output directory below a file", "cannot create directory");
        }
    }
    printf("test_config: 2. %d defective configurations, each refused with its message: the syntax, each of the %d keys left out, a key "
           "twice, a key that is none, every number outside its range, every input file that is not there, a directory that is a "
           "file, an output directory that cannot be made\n", nrefused - n0, NKEYS);
}

/* ========================================================================================
 * 3. The helper the build uses
 * ======================================================================================== */
static const char *helper;
static void call_helper(void)
{
    execl(helper, helper, cfg_file, (char*)NULL);
    printf("cannot run %s\n", helper);
    exit(127);
}
static void test_helper(void)
{
    char want[5*(CFG_PATH_MAX + 2)];
    int rc;
    if ( helper == NULL ) {
        printf("test_config: 3. the helper of the build: not given, not checked (make test hands it over)\n");
        return;
    }
    /* a sound configuration whose input files are not there: the five build inputs, in the
     * order the generator takes them, and nothing created */
    {
        Buf b = {0};
        buf_add(&b, "%s", cfg_text(-1, NULL, NULL, NULL));
        spit(cfg_file, edit(edit(b.s, "f/flux.txt", "f/not_there.txt"), "d/sol", "d/not_there"));
    }
    remove_out();
    rc = run_child(call_helper);
    snprintf(want, sizeof(want), "%s/f/species.txt\n%s/f/network.txt\n%s/f/vmr.txt\n%s/f/list.txt\n%s/f/altitude.txt\n", tmpdir, tmpdir, tmpdir, tmpdir, tmpdir);
    CHECK(rc == 0 && strcmp(child_out, want) == 0, "the helper on a sound configuration ended with %d and printed:\n%s--- expected the five build inputs:\n%s", rc, child_out, want);
    CHECK(!exists(tmp("out")), "the helper created the output directory");
    /* a defective one: the reader's message and a failure status */
    spit(cfg_file, cfg_text(key_index("radiation", "slant_angle"), "90", NULL, NULL));
    rc = run_child(call_helper);
    CHECK(rc == EXIT_FAILURE && strstr(child_out, "FATAL") != NULL && strstr(child_out, "in [0, 90)") != NULL, "the helper on a slant angle of 90 ended with %d and said: %s", rc, child_out);
    spit(cfg_file, cfg_text(key_index("cloud", "ccn"), NULL, NULL, NULL));
    rc = run_child(call_helper);
    CHECK(rc == EXIT_FAILURE && strstr(child_out, "missing key 'ccn'") != NULL, "the helper on a configuration without [cloud] ccn ended with %d and said: %s", rc, child_out);
    printf("test_config: 3. the helper of the build (%s): the five build inputs of a sound configuration, nothing created and no input "
           "file opened; a defective configuration refused with the reader's message\n", helper);
}

int main(int argc, char **argv)
{
    int i;
    if ( argc > 2 ) { fprintf(stderr, "usage: %s [tools/build_inputs]\n", argv[0]); return 2; }
    if ( argc == 2 ) {
        static char abs_helper[4096];
        if ( realpath(argv[1], abs_helper) == NULL ) { printf("FAIL: cannot find the helper %s\n", argv[1]); return 1; }
        helper = abs_helper;
    }
    make_tmpdir("test_config");
    {
        static char real[4096];       /* the reader resolves the configuration's path: compare with the resolved directory */
        if ( realpath(tmpdir, real) != NULL && strlen(real) < sizeof(tmpdir) ) { strcpy(tmpdir, real); snprintf(quiet_path, sizeof(quiet_path), "%s/quiet.log", tmpdir); }
    }
    /* what the configurations name */
    mkdir(tmp("f"), 0700); mkdir(tmp("d"), 0700); mkdir(tmp("d/xs"), 0700); mkdir(tmp("d/sol"), 0700);
    for ( i=0;i<NKEYS;++i ) if ( keys[i].kind == T_FILE ) spit(tmp(keys[i].value), "an input file\n");
    cfg_file = tmp("config.ini");

    test_sound();
    test_refusals();
    test_helper();

    remove_out();
    for ( i=0;i<NKEYS;++i ) if ( keys[i].kind == T_FILE ) remove(tmp(keys[i].value));
    remove(cfg_file); remove(quiet_path);
    rmdir(tmp("d/xs")); rmdir(tmp("d/sol")); rmdir(tmp("d")); rmdir(tmp("f")); rmdir(tmpdir);
    printf("test_config: %d checks, among them %d defective configurations that must be refused\n", ncheck, nrefused);
    if ( nfail ) { printf("test_config: %d checks FAILED\n", nfail); return 1; }
    printf("test_config: all checks passed\n");
    return 0;
}
