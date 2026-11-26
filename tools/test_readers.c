/* Standalone test of the readers of the run inputs (docs/adr/0018, 2026-11-18): the shared strict
 * primitives of src/text_input.c, the readers of src/initialize.c (network hash, species list,
 * network, atmosphere, state, boundary files, special reactions) and the readers of the radiation
 * scheme (Read_Radiation of src/radiation.c: stellar flux, absorber list, cross-section tables,
 * branching ratios, scatterer files, temperature sets). No MKL.
 *
 *     tools/test_readers <config.ini>            (make test runs it on CONFIG)
 *
 * The configuration only says which network the binary was built for: the species list, the
 * network file, the special reactions and the absorber list it names are read as they are
 * shipped; every other input is PLANTED by the test in a temporary directory ($TMPDIR or /tmp),
 * with numbers the test knows, so that what a reader hands back is compared with what was
 * written, not with a second parser.
 *
 * Three kinds of check:
 *   - what a reader returns for a sound file, with comment lines, blank lines, tabs and trailing
 *     comments in it (the one rule of every text input: a blank line and a line starting with
 *     '#' hold nothing);
 *   - a state written by the model's writer, read back and written again is the same file, byte
 *     for byte, and the columns are matched by name;
 *   - EVERY REFUSAL: each defective file is handed to its reader in a child process, which must
 *     end with EXIT_FAILURE and a message that says FATAL and names the defect. A reader that
 *     reads on, crashes or stops for another reason fails the check.
 * tools/mutate_readers.py puts deliberate errors into the readers and requires this test to fail.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/wait.h>

#include "headers/Parameters.h"
#include "headers/structs_integ.h"
#include "headers/config.h"
#include "headers/initialize.h"
#include "headers/text_input.h"
#include "headers/utils.h"
#include "headers/radiation.h"
#include "headers/network_generated.h"

#include "test_support.h"

/* ========================================================================================
 * What the readers are handed
 * ======================================================================================== */
static RunConfig cfg;
static char spc_var_names[NVAR][MLSPCNM], spc_fix_names[NFIX][MLSPCNM], react_names[NREACT][MLRCTNM];
static double A0_2B[NTWOBODY+1], B0_2B[NTWOBODY+1], C0_2B[NTWOBODY+1];
static double A0_3B[NTHREEBODY+1], B0_3B[NTHREEBODY+1], C0_3B[NTHREEBODY+1];
static double Ainf_3B[NTHREEBODY+1], Binf_3B[NTHREEBODY+1], Cinf_3B[NTHREEBODY+1];
static int    branch_ind[NPHOTO+1];
static const char *spname(int s) { return s < NVAR ? spc_var_names[s] : spc_fix_names[s-NVAR]; }

/* the files under test (a case points one of them at a defective file) */
static const char *f_species, *f_network, *f_special, *f_alt, *f_profile, *f_state, *f_top, *f_bottom, *f_vmr;
static const char *f_flux, *f_list, *f_xdir;

/* the planted atmosphere and state */
static double p_alt[NLEVEL], p_alti[NINTERF], p_T[NLEVEL], p_P[NLEVEL], p_K[NLEVEL];
static double p_var[NLEVEL*NVAR], p_fix[NLEVEL*NFIX];

/* scratch outputs of the calls */
static char   o_var_names[NVAR][MLSPCNM], o_fix_names[NFIX][MLSPCNM], o_react[NREACT][MLRCTNM];
static double o_a[9][NREACT+1];
static int    o_branch[NPHOTO+1];
static double o_alt[NLEVEL], o_alti[NINTERF], o_T[NLEVEL], o_P[NLEVEL], o_K[NINTERF];
static double o_var[NLEVEL*NVAR], o_fix[NLEVEL*NFIX], o_time;
static double o_top[NVAR], o_bottom[NVAR];
static int    o_pin[NFIXBOTTOM+1];
static SpecialReactions o_special;
static Radiation rad;

static void call_hash(void)       { Check_Network_Hash(f_species, f_network, "the-configuration"); }
static void call_species(void)    { Read_Species_Names(f_species, o_var_names, o_fix_names); }
static void call_network(void)    { Read_Network(f_network, o_react, o_a[0], o_a[1], o_a[2], o_a[3], o_a[4], o_a[5], o_a[6], o_a[7], o_a[8], o_branch); }
static void call_atmosphere(void) { Read_Atmosphere(f_alt, f_profile, o_alt, o_alti, o_T, o_P, o_K); }
static int  state_reset = 1;
static void call_state(void)      { Read_State(f_state, state_reset, spc_var_names, spc_fix_names, o_var, o_fix, &o_time); }
static void call_boundary(void)   { memcpy(o_var, p_var, sizeof(o_var));
                                    Read_Boundary(f_top, f_bottom, f_vmr, spc_var_names, spc_fix_names, p_fix, o_var, o_top, o_bottom, o_pin); }
static void call_special(void)    { Read_Special_Reactions(f_special, spc_var_names, spc_fix_names, react_names, &o_special); }
static void call_radiation(void)  { Read_Radiation(f_flux, f_list, f_xdir, 60.0, 0.5, 0.0, spc_var_names, spc_fix_names, branch_ind,
                                                   p_T, p_alt, p_alti, &rad); }

/* ========================================================================================
 * 1. The shared primitives
 * ======================================================================================== */
static void test_primitives(void)
{
    static const struct { const char *cell; int ok; double v; } num[] = {
        {"1", 1, 1.0}, {"  1.5e3  ", 1, 1500.0}, {"-0.25\r\n", 1, -0.25}, {".5", 1, 0.5}, {"1E-300", 1, 1e-300},
        {"+7\t", 1, 7.0}, {"12E-6", 1, 12e-6},
        {"", 0, 0}, {"   ", 0, 0}, {"abc", 0, 0}, {"1x", 0, 0}, {"1 2", 0, 0}, {"nan", 0, 0}, {"inf", 0, 0},
        {"-inf", 0, 0}, {"1e999", 0, 0}, {"#1", 0, 0}, {"1,2", 0, 0}, {"--1", 0, 0},
    };
    static const struct { const char *line; int empty; } lin[] = {
        {"", 1}, {"\n", 1}, {"   \t \n", 1}, {"# a comment\n", 1}, {"   # after blanks\n", 1}, {"\r\n", 1},
        {"x\n", 0}, {"  1 # not a comment line\n", 0}, {";\n", 0},
    };
    int i, n, lineno;
    char tok[8], buf[32], *s;
    double v, rows[12];
    const char *path = tmp("prim.txt");
    FILE *fp;

    for ( i=0;i<(int)(sizeof(num)/sizeof(num[0]));++i ) {
        v = -777.0;
        n = Text_Number(num[i].cell, &v);
        CHECK(n == num[i].ok, "Text_Number('%s') returned %d, expected %d", num[i].cell, n, num[i].ok);
        if ( num[i].ok ) CHECK(v == num[i].v, "Text_Number('%s') = %.17g, expected %.17g", num[i].cell, v, num[i].v);
        else             CHECK(v == -777.0, "Text_Number('%s') changed the value it was handed although it refused the cell", num[i].cell);
    }
    CHECK(Text_Number(NULL, &v) == 0, "Text_Number(NULL) must be 0");
    for ( i=0;i<(int)(sizeof(lin)/sizeof(lin[0]));++i )
        CHECK(Text_Line_Is_Empty(lin[i].line) == lin[i].empty, "Text_Line_Is_Empty('%s') must be %d", lin[i].line, lin[i].empty);

    /* tokens: blanks, line ends and comments between them; the line each one is on */
    spit(path, "# head\n  a1  b22 # tail c\n\n\tc333#d\n# only\ne");
    fp = fopen(path, "r");
    {
        static const char *want[] = {"a1", "b22", "c333", "e"};
        static const int   wline[] = {2, 2, 4, 6};
        lineno = 1;
        for ( i=0;i<4;++i ) {
            n = Text_Next_Token(fp, tok, sizeof(tok), &lineno, path);
            CHECK(n == 1 && strcmp(tok, want[i]) == 0 && lineno == wline[i],
                  "token %d: got %d '%s' on line %d, expected '%s' on line %d", i, n, n ? tok : "", lineno, want[i], wline[i]);
        }
        CHECK(Text_Next_Token(fp, tok, sizeof(tok), &lineno, path) == 0, "a fifth token where the file has four");
    }
    fclose(fp);

    /* lines: the next one that holds something, the line counter, the pointer past the blanks */
    spit(path, "\n# c\n   first\n\n# c\nsecond # kept\n");
    fp = fopen(path, "r");
    lineno = 0;
    s = Text_Next_Line(fp, buf, sizeof(buf), &lineno, path);
    CHECK(s != NULL && strcmp(s, "first\n") == 0 && lineno == 3, "Text_Next_Line: first content line, got '%s' at line %d", s ? s : "(null)", lineno);
    s = Text_Next_Line(fp, buf, sizeof(buf), &lineno, path);
    CHECK(s != NULL && strcmp(s, "second # kept\n") == 0 && lineno == 6, "Text_Next_Line: second content line, got '%s' at line %d", s ? s : "(null)", lineno);
    CHECK(Text_Next_Line(fp, buf, sizeof(buf), &lineno, path) == NULL, "Text_Next_Line: a third content line where there is none");
    fclose(fp);

    /* numeric rows after header lines that are not comments */
    spit(path, "first header, 1 2 3\nsecond header\n1 2 3\n# c\n\n  4\t5 6   # trailing\n7 8 9\n");
    n = Read_Numeric_Rows_After(path, 2, 3, 4, rows, "three numbers");
    CHECK(n == 3, "Read_Numeric_Rows_After: %d rows, expected 3", n);
    for ( i=0;i<9;++i ) CHECK(rows[i] == i + 1.0, "Read_Numeric_Rows_After: value %d is %g", i, rows[i]);
    printf("test_readers: 1. the shared primitives: %d cells as numbers or not, comment and blank lines, tokens with comments, "
           "numeric rows after header lines\n", (int)(sizeof(num)/sizeof(num[0])));
}

/* ========================================================================================
 * 2. Species list, network, special reactions, hash (the shipped files)
 * ======================================================================================== */
static void test_network_files(void)
{
    char *species = slurp(cfg.species_names), *network = slurp(cfg.reactions), *special = slurp(cfg.special_reactions);
    char long_line[4000];
    int i, same;
    static double a0[9][NREACT+1];
    static int    b0[NPHOTO+1];
    static char   r0[NREACT][MLRCTNM];
    static SpecialReactions s0;

    /* the shipped files, and the same with a comment and a blank line after every line */
    quiet_begin();
    f_network = cfg.reactions; call_network();
    memcpy(a0, o_a, sizeof(a0)); memcpy(b0, o_branch, sizeof(b0)); memcpy(r0, o_react, sizeof(r0));
    spit(tmp("net_c.txt"), with_comments(network));
    f_network = tmp("net_c.txt"); call_network();
    f_network = cfg.reactions;
    quiet_end();
    same = 1;
    for ( i=0;i<NTWOBODY;++i )   if ( a0[0][i] != o_a[0][i] || a0[1][i] != o_a[1][i] || a0[2][i] != o_a[2][i] ) same = 0;
    for ( i=0;i<NTHREEBODY;++i ) { int c; for ( c=3;c<9;++c ) if ( a0[c][i] != o_a[c][i] ) same = 0; }
    for ( i=0;i<NPHOTO;++i )     if ( b0[i] != o_branch[i] ) same = 0;
    for ( i=0;i<NREACT;++i )     if ( strcmp(r0[i], o_react[i]) != 0 ) same = 0;
    CHECK(same, "the network read with a comment and a blank line after every line differs from the network as shipped");
    for ( i=0;i<NREACT;++i ) CHECK(strcmp(r0[i], react_names[i]) == 0 && r0[i][0] != '\0', "reaction %d has no formula", i);
    for ( i=0;i<NPHOTO;++i ) CHECK(b0[i] >= 1, "photolysis %d has branch column %d", i, b0[i]);

    quiet_begin();
    call_special(); s0 = o_special;
    spit(tmp("special_c.txt"), with_comments(special));
    f_special = tmp("special_c.txt"); call_special();
    f_special = cfg.special_reactions;
    quiet_end();
    same = ( s0.n == o_special.n );
    for ( i=0;same && i<s0.n;++i )
        if ( s0.form[i] != o_special.form[i] || s0.target[i] != o_special.target[i] || s0.ref[i] != o_special.ref[i] ||
             s0.tb[i] != o_special.tb[i] || s0.a[i] != o_special.a[i] || s0.b[i] != o_special.b[i] ||
             s0.c[i] != o_special.c[i] || s0.d[i] != o_special.d[i] ) same = 0;
    CHECK(same, "the special reactions read with comments after every line differ from the file as shipped");
    for ( i=0;i<s0.n;++i ) CHECK(s0.target[i] >= 0 && s0.target[i] < NREACT, "special reaction %d has target %d", i, s0.target[i]);

    /* the hash guard */
    expect(call_hash, "the shipped species list and network", NULL);
    try_text(&f_species, append(species, "# one more comment\n"), call_hash, "hash: a species list with one comment more", "was not generated from");
    try_text(&f_network, append(network, "\n"), call_hash, "hash: a network with one line end more", "was not generated from");
    f_species = tmp("no_such_file"); expect(call_hash, "hash: no species list", "cannot open"); f_species = cfg.species_names;

    /* the species list */
    expect(call_species, "the shipped species list", NULL);
    try_text(&f_species, with_comments(species), call_species, "species list with comments after every line", NULL);
    try_text(&f_species, append(species, "OneTooMany\n"), call_species, "species list: one fixed species more", "more than NFIX");
    try_text(&f_species, drop_last_content_line(species), call_species, "species list: one species fewer", "but Parameters.h has NVAR");
    try_text(&f_species, append("Early\n", species), call_species, "species list: a name before the first header", "appears before a");
    try_text(&f_species, edit_line(species, spc_var_names[0], "A_name_that_is_far_too_long"), call_species, "species list: a long name", "is longer than MLSPCNM-1");
    try_text(&f_species, edit_line(species, "M", "NotM"), call_species, "species list: no M where it belongs", "not 'M'");
    f_species = tmp("no_such_file"); expect(call_species, "species list: no file", "cannot open"); f_species = cfg.species_names;

    /* the network */
    expect(call_network, "the shipped network", NULL);
    try_text(&f_network, append(network, "9990 [ O + O -> O2 ] 1.0 0.0 0.0\n"), call_network, "network: a two-body line after the photolyses", "out of order");
    try_text(&f_network, append(network, "9991 [ O2 -> O + O ] O2 1\n"), call_network, "network: one photolysis more", "more than NPHOTO");
    try_text(&f_network, append(network, "9992 [ O2 -> O + O ] O2\n"), call_network, "network: a photolysis without its branch column", "more than NPHOTO");
    try_text(&f_network, append(network, "9993 O + O 1 0 0\n"), call_network, "network: a line without brackets", "expected '<id> [ formula ] ...'");
    try_text(&f_network, append(network, "9994 [   ] O2 1\n"), call_network, "network: an empty formula", "empty formula");
    try_text(&f_network, append(network, "9995 [ A -> B ] 1.0 2.0\n"), call_network, "network: two numbers after the formula", "unexpected column structure");
    try_text(&f_network, drop_last_content_line(network), call_network, "network: one reaction fewer", "but Parameters.h has NTWOBODY");
    memset(long_line, 'x', sizeof(long_line) - 1); long_line[sizeof(long_line)-1] = '\0'; memcpy(long_line, "9996 [ ", 7);
    try_text(&f_network, append(network, long_line), call_network, "network: a formula longer than the name length", "FATAL");
    f_network = tmp("no_such_file"); expect(call_network, "network: no file", "cannot open"); f_network = cfg.reactions;

    /* the special reactions (the reader is the one of 2026-10-08; none of its refusals was tested) */
    expect(call_special, "the shipped special reactions", NULL);
    {
        Buf b = {0};
        buf_add(&b, "NOFORM | %s | | | 1 | 1\n", react_names[0]);
        try_text(&f_special, append(special, b.s), call_special, "special reactions: an unknown form", "unknown form");
        b.len = 0; buf_add(&b, "PRESCALE_M | No + Such -> Reaction | | | 1 | 1\n");
        try_text(&f_special, append(special, b.s), call_special, "special reactions: a target that is no reaction", "target reaction not found");
        b.len = 0; buf_add(&b, "LINDEMANN | %s | | | |\n", react_names[NTWOBODY > 0 ? 0 : 0]);
        try_text(&f_special, append(special, b.s), call_special, "special reactions: LINDEMANN without a third body", "LINDEMANN requires third_body");
        b.len = 0; buf_add(&b, "LINDEMANN | %s | NoSuchSp | | |\n", react_names[0]);
        try_text(&f_special, append(special, b.s), call_special, "special reactions: a third body that is no species", "third_body species not found");
        b.len = 0; buf_add(&b, "REVERSE_EQ | %s | | | |\n", react_names[0]);
        try_text(&f_special, append(special, b.s), call_special, "special reactions: REVERSE_EQ without a reference", "REVERSE_EQ requires ref");
        b.len = 0; buf_add(&b, "PRESCALE_M | %s | | | 1 | 1 | 2 | 3\n", react_names[0]);
        try_text(&f_special, append(special, b.s), call_special, "special reactions: columns c and d on a form without them", "only used by TROE");
        if ( NTWOBODY > 0 ) {
            b.len = 0; buf_add(&b, "TROE | %s | M | | 0.6 |\n", react_names[0]);
            try_text(&f_special, append(special, b.s), call_special, "special reactions: TROE on a two-body reaction", "TROE target must be a three-body reaction");
        }
        try_text(&f_special, append(special, "one column only\n"), call_special, "special reactions: a row without columns", "expected '|'-delimited columns");
    }
    f_special = tmp("no_such_file"); expect(call_special, "special reactions: no file", "cannot open"); f_special = cfg.special_reactions;

    printf("test_readers: 2. the shipped species list, network (%d reactions) and special reactions (%d rows): the same with a "
           "comment after every line; the hash guard; their refusals\n", NREACT, s0.n);
    free(species); free(network); free(special);
}

/* ========================================================================================
 * 3. The atmosphere
 * ======================================================================================== */
static char *altitude_text(int per_line)
{
    Buf b = {0};
    int i;
    buf_add(&b, "# level-centre altitudes, cm\n");
    for ( i=0;i<NLEVEL;++i ) buf_add(&b, "%.17g%s", p_alt[i], ( (i+1) % per_line == 0 ) ? "\n" : "  ");
    buf_add(&b, "   # the end\n");
    return b.s;
}
static char *profile_text(int with_comments_in)
{
    Buf b = {0};
    int i;
    buf_add(&b, "# (dyne/cm2) (K)     (cm2/s)\nPressure\tTemp  \t Kzz\n");
    for ( i=0;i<NLEVEL;++i ) {
        buf_add(&b, "%.17g %.17g\t%.17g%s\n", p_P[i], p_T[i], p_K[i], ( with_comments_in && i % 5 == 0 ) ? "   # a trailing comment" : "");
        if ( with_comments_in && i % 7 == 3 ) buf_add(&b, "# a comment line\n\n");
    }
    return b.s;
}
static void test_atmosphere(void)
{
    int i, v;
    char *alt = altitude_text(1), *prof = profile_text(0), *row;
    Buf b = {0};

    for ( v=0;v<2;++v ) {
        spit(tmp("alt.txt"), altitude_text(v == 0 ? 1 : 6));
        spit(tmp("prof.txt"), profile_text(v));
        f_alt = tmp("alt.txt"); f_profile = tmp("prof.txt");
        quiet_begin(); call_atmosphere(); quiet_end();
        for ( i=0;i<NLEVEL;++i ) {
            CHECK(o_alt[i] == p_alt[i], "altitude %d: %.17g, written %.17g", i, o_alt[i], p_alt[i]);
            CHECK(o_T[i] == p_T[i], "temperature %d: %.17g, written %.17g", i, o_T[i], p_T[i]);
            CHECK(o_P[i] == p_P[i]*1.0e-1, "pressure %d: %.17g Pa, written %.17g dyn cm-2", i, o_P[i], p_P[i]);
        }
        for ( i=1;i<NLEVEL;++i ) {
            CHECK(o_alti[i] == 0.5*(p_alt[i] + p_alt[i-1]), "interface %d is not half way between its levels: %.17g", i, o_alti[i]);
            CHECK(close_rel(o_K[i], 0.5*(p_K[i] + p_K[i-1]), 1e-12), "Kzz at interface %d: %.17g, half way between %.17g and %.17g", i, o_K[i], p_K[i-1], p_K[i]);
        }
        CHECK(close_rel(o_alti[0], p_alt[0] - 0.5*(p_alt[1] - p_alt[0]), 1e-14) || fabs(o_alti[0] - (p_alt[0] - 0.5*(p_alt[1] - p_alt[0]))) < 1e-6,
              "bottom interface %.17g", o_alti[0]);
        CHECK(close_rel(o_alti[NINTERF-1], p_alt[NLEVEL-1] + 0.5*(p_alt[NLEVEL-1] - p_alt[NLEVEL-2]), 1e-14), "top interface %.17g", o_alti[NINTERF-1]);
        CHECK(o_K[0] == p_K[0] && o_K[NINTERF-1] == p_K[NLEVEL-1], "Kzz at the two outer interfaces must be the outer levels' values: %g %g", o_K[0], o_K[NINTERF-1]);
    }
    memcpy(p_alti, o_alti, sizeof(p_alti));

    /* refusals: the altitude grid */
    f_alt = tmp("alt.txt"); f_profile = tmp("prof.txt");
    spit(f_alt, alt); spit(f_profile, prof);
    expect(call_atmosphere, "the planted atmosphere", NULL);
    buf_add(&b, "%.17g", p_alt[NLEVEL-1]);
    try_text(&f_alt, edit(alt, b.s, ""), call_atmosphere, "altitude grid: one value fewer", "holds fewer than NLEVEL");
    try_text(&f_alt, edit(alt, b.s, "top"), call_atmosphere, "altitude grid: a word for a value", "holds fewer than NLEVEL");
    try_text(&f_alt, append(alt, "9.9e9\n"), call_atmosphere, "altitude grid: one value more", "holds more than NLEVEL");
    try_text(&f_alt, append(alt, "and a word\n"), call_atmosphere, "altitude grid: a word after the values", "holds more than NLEVEL");
    try_text(&f_alt, edit(alt, b.s, "0.0"), call_atmosphere, "altitude grid: a value below the one before", "altitudes must increase");
    b.len = 0; buf_add(&b, "%.17g\n%.17g", p_alt[2], p_alt[2]);
    {
        Buf c = {0};
        buf_add(&c, "%.17g\n%.17g", p_alt[2], p_alt[3]);
        try_text(&f_alt, edit(alt, c.s, b.s), call_atmosphere, "altitude grid: a value twice", "altitudes must increase");
    }
    f_alt = tmp("no_such_file"); expect(call_atmosphere, "altitude grid: no file", "cannot open"); f_alt = tmp("alt.txt");
    spit(f_alt, alt);

    /* refusals: the profile */
    row = strrchr(drop_last_line(prof), '\n');
    b.len = 0; buf_add(&b, "%.17g %.17g\t%.17g", p_P[NLEVEL-1], p_T[NLEVEL-1], p_K[NLEVEL-1]);
    try_text(&f_profile, drop_last_line(prof), call_atmosphere, "profile: one row fewer", "holds fewer than NLEVEL");
    try_text(&f_profile, append(prof, "1.0 200.0 1.0e4\n"), call_atmosphere, "profile: one row more", "more than");
    try_text(&f_profile, edit(prof, b.s, "1.0 warm 1.0e4"), call_atmosphere, "profile: a word for a temperature", "column 2 is not a number");
    try_text(&f_profile, edit(prof, b.s, "1.0 200.0"), call_atmosphere, "profile: a row of two numbers", "column 3 is not a number");
    try_text(&f_profile, edit(prof, b.s, "1.0 200.0 1.0e4 5.0"), call_atmosphere, "profile: a row of four numbers", "found extra text");
    f_profile = tmp("no_such_file"); expect(call_atmosphere, "profile: no file", "cannot open"); f_profile = tmp("prof.txt");
    (void)row;
    printf("test_readers: 3. the atmosphere: a planted grid and profile of %d levels, with and without comments, read back exactly; "
           "interfaces and Kzz on them; its refusals\n", NLEVEL);
}

/* ========================================================================================
 * 4. The state
 * ======================================================================================== */
static void write_state(const char *dir, const double *var, const double *fix, double time, int tag)
{
    WriteOutput_csv(dir, p_alt, (double*)var, (double*)fix, spc_var_names, spc_fix_names, time, 0, NULL, NULL, tag);
}
static void test_state(void)
{
    int i, j, col[NSPEC];
    char cell[64], *text, *text2;
    const char *a = tmp("out_00001.csv"), *b2 = tmp("out_00002.csv");
    Buf b = {0};

    write_state(tmpdir, p_var, p_fix, 1.2345678e7, 1);
    text = slurp(a);

    /* read back: every number is the number its 13.6e cell holds; the time; the reset */
    f_state = a;
    state_reset = 0;
    quiet_begin(); call_state(); quiet_end();
    CHECK(o_time == 1.234568e7, "elapsed time %.17g, the file holds 1.234568e+07", o_time);
    for ( i=0;i<NLEVEL;++i ) {
        for ( j=0;j<NVAR;++j ) { snprintf(cell, sizeof(cell), "%13.6e", p_var[i*NVAR+j]);
            CHECK(o_var[i*NVAR+j] == strtod(cell, NULL), "level %d %s: %.17g, the cell holds %s", i, spc_var_names[j], o_var[i*NVAR+j], cell); }
        for ( j=0;j<NFIX;++j ) { snprintf(cell, sizeof(cell), "%13.6e", p_fix[i*NFIX+j]);
            CHECK(o_fix[i*NFIX+j] == strtod(cell, NULL), "level %d %s: %.17g, the cell holds %s", i, spc_fix_names[j], o_fix[i*NFIX+j], cell); }
    }
    /* written again it is the same file */
    write_state(tmpdir, o_var, o_fix, o_time, 2);
    text2 = slurp(b2);
    CHECK(strcmp(text, text2) == 0, "a state written, read and written again is not the same file");
    state_reset = 1;
    quiet_begin(); call_state(); quiet_end();
    CHECK(o_time == 0.0, "with the reset the elapsed time must be zero, it is %g", o_time);

    /* columns are matched by name: the same state with its columns reversed, comment and blank
     * lines between the rows, a line end after the last row, and CR LF line ends */
    for ( j=0;j<NSPEC;++j ) col[j] = NSPEC - 1 - j;
    buf_add(&b, "Time (seconds):\r\n# a comment\r\n 1.234568e+07\r\n\r\nAltitude");
    for ( j=0;j<NSPEC;++j ) buf_add(&b, ",%s", spname(col[j]));
    for ( i=0;i<NLEVEL;++i ) {
        buf_add(&b, "\r\n%13.6e", p_alt[i]);
        for ( j=0;j<NSPEC;++j ) buf_add(&b, ",%13.6e", col[j] < NVAR ? p_var[i*NVAR+col[j]] : p_fix[i*NFIX+col[j]-NVAR]);
        if ( i % 9 == 4 ) buf_add(&b, "\r\n# a comment between the rows\r\n");
    }
    buf_add(&b, "\r\n\r\n");
    {
        static double v1[NLEVEL*NVAR], f1[NLEVEL*NFIX];
        memcpy(v1, o_var, sizeof(v1)); memcpy(f1, o_fix, sizeof(f1));
        spit(tmp("state_rev.csv"), b.s);
        f_state = tmp("state_rev.csv");
        memset(o_var, 0, sizeof(o_var)); memset(o_fix, 0, sizeof(o_fix));
        quiet_begin(); call_state(); quiet_end();
        CHECK(memcmp(v1, o_var, sizeof(v1)) == 0 && memcmp(f1, o_fix, sizeof(f1)) == 0,
              "the state with its columns reversed, comments and CR LF line ends is not the state");
    }

    /* refusals */
    f_state = a;
    expect(call_state, "the planted state", NULL);
    try_text(&f_state, "", call_state, "state: an empty file", "is empty");
    try_text(&f_state, "Time (seconds):\n", call_state, "state: nothing after the label", "expected the elapsed time");
    try_text(&f_state, edit(text, "\n 1.234568e+07\n", "\nlater\n"), call_state, "state: a word for the elapsed time", "expected the elapsed time");
    try_text(&f_state, "Time (seconds):\n 0.0\n", call_state, "state: no header row", "no header row of species names");
    b.len = 0; buf_add(&b, ",%s", spc_var_names[0]);
    try_text(&f_state, edit(text, b.s, ",Nope"), call_state, "state: a column that is no species", "is not in the species list");
    try_text(&f_state, edit(text, b.s, ""), call_state, "state: a species without a column", "missing;");
    {
        Buf c = {0};
        buf_add(&c, ",%s", spc_var_names[NVAR-1]);
        b.len = 0; buf_add(&b, ",%s", spc_var_names[NVAR-2]);
        /* the header ends with the last variable species: put it where the one before it stands */
        if ( NVAR >= 2 && strstr(text, b.s) != NULL )
            try_text(&f_state, edit(text, b.s, c.s), call_state, "state: a species with two columns", "repeated;");
    }
    b.len = 0; buf_add(&b, ",%s\n", spc_var_names[NVAR-1]);
    {
        Buf c = {0};
        buf_add(&c, ",%s,%s\n", spc_var_names[NVAR-1], spc_var_names[0]);
        try_text(&f_state, edit(text, b.s, c.s), call_state, "state: one column more than species", "must name each of the");
    }
    {
        /* the last row: its first cell, its last cell */
        char *rows = drop_last_line(text), last[1 << 16], *first_comma, *last_comma;
        snprintf(last, sizeof(last), "%s", text + strlen(rows));
        first_comma = strchr(last, ','); last_comma = strrchr(last, ',');
        b.len = 0; buf_add(&b, "%sx%s", rows, first_comma);
        try_text(&f_state, b.s, call_state, "state: a word for the altitude of a row", "the altitude of the row");
        b.len = 0; buf_add(&b, "%s%.*s", rows, (int)(last_comma - last), last);
        try_text(&f_state, b.s, call_state, "state: a row one value short", "has fewer than");
        b.len = 0; buf_add(&b, "%s%s,1.0", rows, last);
        try_text(&f_state, b.s, call_state, "state: a row with one value more", "has more than");
        b.len = 0; buf_add(&b, "%s%.*s,abc", rows, (int)(last_comma - last), last);
        try_text(&f_state, b.s, call_state, "state: a word for a number density", "is not a number");
        b.len = 0; buf_add(&b, "%s%.*s,nan", rows, (int)(last_comma - last), last);
        try_text(&f_state, b.s, call_state, "state: nan for a number density", "is not a number");
        b.len = 0; buf_add(&b, "%s%.*s,1.0 2.0", rows, (int)(last_comma - last), last);
        try_text(&f_state, b.s, call_state, "state: two numbers in a cell", "is not a number");
        try_text(&f_state, rows, call_state, "state: one row fewer than levels", "fewer than NLEVEL");
        b.len = 0; buf_add(&b, "%s\n%s", text, last);
        try_text(&f_state, b.s, call_state, "state: one row more than levels", "more than NLEVEL");
    }
    f_state = tmp("no_such_file"); expect(call_state, "state: no file", "cannot open"); f_state = a;
    printf("test_readers: 4. the state: %d species on %d levels written by the model's writer, read back cell for cell, written again "
           "byte for byte; columns matched by name; the reset; its refusals\n", NSPEC, NLEVEL);
    free(text); free(text2);
}

/* ========================================================================================
 * 5. The boundary files
 * ======================================================================================== */
static void test_boundary(void)
{
    Buf top = {0}, bot = {0}, vmr = {0}, b = {0};
    int i, k, n = NVAR;
    const int s0 = 0, s1 = n > 3 ? 3 : n - 1, s2 = n > 5 ? 5 : n - 1, sb = n > 1 ? 1 : 0;
    char long_line[3200];
    char *top_s, *vmr_s;

    buf_add(&top, "#species flux [cm-2 s-1]\n%s   -5.03E11\n\n   # a comment after blanks\n%s\t9.0E8   # a trailing comment\n",
            spc_var_names[s0], spc_var_names[s1]);
    if ( s2 != s1 ) buf_add(&top, "  %s 0\n", spc_var_names[s2]);
    /* no header line at all: the first line is a row and must be read */
    buf_add(&bot, "%s 1.5e3\n", spc_var_names[sb]);
    buf_add(&vmr, "# fixed mixing ratios at the bottom\n");
    for ( k=0;k<NFIXBOTTOM;++k ) buf_add(&vmr, "%s  %dE-6%s\n", spc_var_names[NVAR-1-k], k + 1, k % 2 ? "" : "\n# a comment between the rows");
    spit(tmp("top.txt"), top.s); spit(tmp("bot.txt"), bot.s); spit(tmp("vmr.txt"), vmr.s);
    f_top = tmp("top.txt"); f_bottom = tmp("bot.txt"); f_vmr = tmp("vmr.txt");
    top_s = top.s; vmr_s = vmr.s;

    quiet_begin(); call_boundary(); quiet_end();
    for ( i=0;i<NVAR;++i ) {
        double want = ( i == s0 ) ? -5.03e11 : ( i == s1 ) ? 9.0e8 : 0.0;
        CHECK(o_top[i] == want, "top flux of %s: %g, the file gives %g", spc_var_names[i], o_top[i], want);
        want = ( i == sb ) ? 1.5e3 : 0.0;
        CHECK(o_bottom[i] == want, "bottom flux of %s: %g, the file gives %g (its first line is a row, not a header)", spc_var_names[i], o_bottom[i], want);
    }
    for ( k=0;k<NFIXBOTTOM;++k ) {
        const int s = NVAR - 1 - k;
        char cell[32];
        snprintf(cell, sizeof(cell), "%dE-6", k + 1);
        CHECK(o_pin[k] == s, "pinned species %d: index %d, the file names %s (%d)", k, o_pin[k], spc_var_names[s], s);
        CHECK(o_var[0*NVAR+s] == strtod(cell, NULL)*p_fix[0*NFIX+INDSPCM], "%s at the bottom: %.17g, the file's mixing ratio times M is %.17g",
              spc_var_names[s], o_var[0*NVAR+s], strtod(cell, NULL)*p_fix[0*NFIX+INDSPCM]);
    }
    {
        int untouched = 1;
        for ( i=0;i<NLEVEL*NVAR;++i ) {
            int pinned = 0;
            for ( k=0;k<NFIXBOTTOM;++k ) if ( i == NVAR - 1 - k ) pinned = 1;
            if ( !pinned && o_var[i] != p_var[i] ) untouched = 0;
        }
        CHECK(untouched, "the boundary reader changed a number density other than the pinned ones at the bottom level");
    }

    /* refusals: each on the top-flux file, and the two other files read by the same rule */
    expect(call_boundary, "the planted boundary files", NULL);
    try_text(&f_top, "NoSuchSp 1.0\n", call_boundary, "top flux: a species the list lacks", "is not a species of the species list");
    b.len = 0; buf_add(&b, "%s 1.0\n", spc_fix_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: a fixed species", "is a fixed species");
    b.len = 0; buf_add(&b, "%s 1.0\n%s 2.0\n", spc_var_names[0], spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: a species twice", "is listed twice");
    b.len = 0; buf_add(&b, "%s\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: a species without a value", "must be followed by one number");
    b.len = 0; buf_add(&b, "%s   # 1.0\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: the value inside a comment", "must be followed by one number");
    b.len = 0; buf_add(&b, "%s much\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: a word for a value", "must be followed by one number");
    b.len = 0; buf_add(&b, "%s 1.0 2.0\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: two values", "must be followed by one number");
    b.len = 0; buf_add(&b, "%s inf\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: an infinite value", "must be followed by one number");
    b.len = 0; buf_add(&b, "%sX 1.0\n", spc_var_names[0]);
    try_text(&f_top, b.s, call_boundary, "top flux: a name that only starts like a species", "is not a species of the species list");
    try_text(&f_top, "A_name_that_is_far_too_long 1.0\n", call_boundary, "top flux: a long name", "is not a species of the species list");
    memset(long_line, ' ', sizeof(long_line) - 1); long_line[sizeof(long_line)-2] = '\n'; long_line[sizeof(long_line)-1] = '\0';
    memcpy(long_line, spc_var_names[0], strlen(spc_var_names[0]));
    try_text(&f_top, long_line, call_boundary, "top flux: a line longer than the reader's buffer", "longer than");
    try_text(&f_top, edit(top_s, "#species", "species"), call_boundary, "top flux: a header line that is not a comment", "is not a species of the species list");
    try_text(&f_top, "# nothing but a comment\n\n", call_boundary, "top flux: no row at all (every flux zero)", NULL);
    f_top = tmp("no_such_file"); expect(call_boundary, "top flux: no file", "cannot open"); f_top = tmp("top.txt");
    try_text(&f_bottom, "NoSuchSp 1.0\n", call_boundary, "bottom flux: a species the list lacks", "is not a species of the species list");
    b.len = 0; buf_add(&b, "%s\n", spc_var_names[0]);
    try_text(&f_bottom, b.s, call_boundary, "bottom flux: a species without a value", "must be followed by one number");
    try_text(&f_vmr, edit(vmr_s, spc_var_names[NVAR-1], "NoSuchSp"), call_boundary, "bottom mixing ratios: a species the list lacks", "is not a species of the species list");
    if ( NFIXBOTTOM >= 1 ) {
        try_text(&f_vmr, edit(vmr_s, "1E-6", "little"), call_boundary, "bottom mixing ratios: a word for a value", "must be followed by one number");
        try_text(&f_vmr, drop_last_content_line(vmr_s), call_boundary, "bottom mixing ratios: one pinned species fewer than the build", "but Parameters.h has NFIXBOTTOM");
    }
    if ( NFIXBOTTOM < NVAR ) {
        b.len = 0; buf_add(&b, "%s 1E-9\n", spc_var_names[0]);
        try_text(&f_vmr, append(vmr_s, b.s), call_boundary, "bottom mixing ratios: one pinned species more than the build", "but Parameters.h has NFIXBOTTOM");
    }
    if ( NFIXBOTTOM >= 2 ) {
        b.len = 0; buf_add(&b, "%s", spc_var_names[NVAR-2]);
        try_text(&f_vmr, edit(vmr_s, b.s, spc_var_names[NVAR-1]), call_boundary, "bottom mixing ratios: a species twice", "is listed twice");
    }
    printf("test_readers: 5. the boundary files: planted fluxes and %d pinned species with comments, blank lines, tabs and no header "
           "line; the pinned number density = mixing ratio x M; their refusals\n", NFIXBOTTOM);
}

/* ========================================================================================
 * 6. The readers of the radiation scheme, on a planted cross-section directory
 * ======================================================================================== */
#define NBRANCH 9
#define W_LO 150.0
#define W_HI 600.0
static double xs_abs(int s, double w)  { return (s + 1)*1.0e-20*(1.0 + w/1000.0); }
static double xs_dis(int s, double w)  { return (s + 1)*3.0e-21*(2.0 + w/500.0); }
static double br_val(int s, int c)     { return 0.1*c + 0.001*s; }
static double ray_val(int s, double w) { return (s + 1)*1.0e-27*(1.0 + w/100.0); }
static double mie_val(int s, double w) { return (s + 1)*1.0e-9*(1.0 + w/300.0); }
static double mie_g(double w)          { return 0.5 + 1.0e-4*w; }
static const double w_rows[3] = { W_LO, 300.0, W_HI };

static char *cross_text(int s, double factor, int with_comments_in)
{
    Buf b = {0};
    int r;
    /* one header line, which is not a comment line: it is skipped whatever it holds */
    buf_add(&b, "wavelength [nm], absorption, dissociation, ionisation [cm2]\n");
    for ( r=0;r<3;++r ) {
        buf_add(&b, "%.17g, %.17g,%.17g,   7.0\n", w_rows[r], factor*xs_abs(s, w_rows[r]), factor*xs_dis(s, w_rows[r]));
        if ( with_comments_in && r == 0 ) buf_add(&b, "# a comment among the rows\n\n");
    }
    return b.s;
}
static char *branch_text(int s)
{
    Buf b = {0};
    int r, c;
    buf_add(&b, "# branching ratios\nwavelength, branch 1, branch 2, ...\n");    /* two header lines, whatever they hold */
    for ( r=0;r<3;++r ) {
        buf_add(&b, "%.17g", w_rows[r]);
        for ( c=1;c<=NBRANCH;++c ) buf_add(&b, ",%.17g", br_val(s, c));
        buf_add(&b, "\n");
    }
    return b.s;
}
static char *scat_text(int s, int is_mie)
{
    Buf b = {0};
    int r;
    buf_add(&b, "# wavelength [nm]  scattering cross section [cm2]%s\n\n", is_mie ? "  asymmetry factor" : "");
    for ( r=0;r<3;++r ) {
        if ( is_mie ) buf_add(&b, "%.17g\t%.17g  %.17g\n", w_rows[r], mie_val(s, w_rows[r]), mie_g(w_rows[r]));
        else          buf_add(&b, "  %.17g %.17g\n", w_rows[r], ray_val(s, w_rows[r]));
    }
    return b.s;
}
static char xdir[1200];
static const char *xpath(const char *fmt, const char *sp)    /* a path in the planted directory (never freed) */
{
    char rel[200], path[1500];
    snprintf(rel, sizeof(rel), fmt, sp, sp);
    snprintf(path, sizeof(path), "%s/%s", xdir, rel);
    return strdup(path);
}
static void make_dir(const char *path) { if ( mkdir(path, 0700) != 0 ) { printf("FAIL: cannot create %s\n", path); exit(1); } }

static void test_radiation_readers(void)
{
    char *list = slurp(cfg.cross_section_list);
    char entry[NCRSAB][64], tok[64];
    int  ent_sp[NCRSAB], n_ent = 0, i, j, k, s, s_set, i_ray = -1, i_mie = -1, nset_ab = 0, nset_ph = 0;
    FILE *fp;
    Buf b = {0};
    double T_lo = 100.0, T_hi = 900.0;

    /* the entries of the shipped absorber list */
    fp = fopen(cfg.cross_section_list, "r");
    while ( n_ent < NCRSAB && Text_Next_Token(fp, tok, sizeof(tok), NULL, cfg.cross_section_list) ) {
        const char *name = strchr(tok, '/') ? strchr(tok, '/') + 1 : tok;
        snprintf(entry[n_ent], sizeof(entry[n_ent]), "%s", tok);
        ent_sp[n_ent] = -1;
        for ( s=0;s<NSPEC;++s ) if ( strcmp(spname(s), name) == 0 ) ent_sp[n_ent] = s;
        if ( strncmp(tok, "rayleigh/", 9) == 0 && i_ray < 0 ) i_ray = n_ent;
        if ( strncmp(tok, "mie/", 4) == 0 && i_mie < 0 )      i_mie = n_ent;
        ++n_ent;
    }
    fclose(fp);
    CHECK(n_ent == NCRSAB, "the shipped absorber list has %d entries, the build %d", n_ent, NCRSAB);

    /* the planted directory: a table of every kind for every species */
    snprintf(xdir, sizeof(xdir), "%s/xs", tmpdir);
    make_dir(xdir); make_dir(xpath("rayleigh%.0s%.0s", "")); make_dir(xpath("mie%.0s%.0s", ""));
    for ( s=0;s<NSPEC;++s ) {
        make_dir(xpath("%s%.0s", spname(s)));
        spit(xpath("%s/%s_cross.csv", spname(s)), cross_text(s, 1.0, s % 2));
        spit(xpath("%s/%s_branch.csv", spname(s)), branch_text(s));
        spit(xpath("rayleigh/%s_scat.txt%.0s", spname(s)), scat_text(s, 0));
        spit(xpath("mie/%s_scat.txt%.0s", spname(s)), scat_text(s, 1));
    }
    /* a temperature set for one species, the first absorber that is also photolysed if there is
     * one: two tables, 1 and 3 times the single one, at temperatures that bracket every level */
    s_set = ent_sp[0];
    for ( k=IRAYLEIGH-1;k>=0;--k ) for ( i=0;i<NPHOTO;++i ) if ( gen_photo_species[i] == ent_sp[k] ) s_set = ent_sp[k];
    snprintf(tok, sizeof(tok), "%s/%s_cross_100K.csv", spname(s_set), spname(s_set));
    spit(xpath("%s%.0s", tok), cross_text(s_set, 1.0, 1));
    snprintf(tok, sizeof(tok), "%s/%s_cross_900K.csv", spname(s_set), spname(s_set));
    spit(xpath("%s%.0s", tok), cross_text(s_set, 3.0, 0));
    buf_add(&b, "# species  temperatures [K]\n\n%s  100 900   # two tables\nNope 200 300\n", spname(s_set));
    spit(xpath("temperatures.txt%.0s%.0s", ""), b.s);
    /* the stellar flux: linear in wavelength over more than the grid */
    b.len = 0; buf_add(&b, "# wavelength [nm]  flux\n");
    for ( i=0;i<=85;++i ) buf_add(&b, "%.17g  %.17g\n", 70.0 + 10.0*i, 1000.0 + (70.0 + 10.0*i));
    spit(tmp("flux.txt"), b.s);
    f_flux = tmp("flux.txt"); f_list = cfg.cross_section_list; f_xdir = xdir;

    quiet_begin(); call_radiation(); quiet_end();
    for ( j=0;j<NWAVE13;++j ) {
        const double w = rad.waves[j];
        const int inside = ( w > W_LO + 1e-6 && w < W_HI - 1e-6 ), outside = ( w < W_LO - 1e-6 || w > W_HI + 1e-6 );
        CHECK(close_rel(rad.stel_flux[j], (1000.0 + w)*1.0e-7*pow(R_STEL/R_ORBIT, 2.0), 1e-12), "stellar flux at %g nm: %.17g", w, rad.stel_flux[j]);
        for ( k=0;k<NCRSAB;++k ) {
            s = ent_sp[k];
            if ( k < IRAYLEIGH ) {
                if ( inside )  CHECK(close_rel(rad.absorbers.cross[k][j], xs_abs(s, w), 1e-12), "absorber %s at %g nm: %.17g, column 2 of its table gives %.17g", entry[k], w, rad.absorbers.cross[k][j], xs_abs(s, w));
                if ( outside ) CHECK(rad.absorbers.cross[k][j] == 0.0, "absorber %s at %g nm, outside its table: %g", entry[k], w, rad.absorbers.cross[k][j]);
            } else if ( strncmp(entry[k], "mie/", 4) == 0 ) {
                if ( inside )  CHECK(close_rel(rad.absorbers.cross[k][j], mie_val(s, w), 1e-12) && close_rel(rad.absorbers.asym[k][j], mie_g(w), 1e-12),
                                     "scatterer %s at %g nm: %.17g with g %.17g", entry[k], w, rad.absorbers.cross[k][j], rad.absorbers.asym[k][j]);
                if ( outside ) CHECK(rad.absorbers.cross[k][j] == 0.0 && rad.absorbers.asym[k][j] == CONST_ag0, "scatterer %s at %g nm, outside its table", entry[k], w);
            } else {
                if ( inside )  CHECK(close_rel(rad.absorbers.cross[k][j], ray_val(s, w), 1e-12) && rad.absorbers.asym[k][j] == CONST_ag0,
                                     "scatterer %s at %g nm: %.17g with g %g", entry[k], w, rad.absorbers.cross[k][j], rad.absorbers.asym[k][j]);
                if ( outside ) CHECK(rad.absorbers.cross[k][j] == 0.0, "scatterer %s at %g nm, outside its table", entry[k], w);
            }
        }
        for ( i=0;i<NPHOTO;++i ) {
            s = gen_photo_species[i];
            if ( inside )  CHECK(close_rel(rad.photolysis.cross[i][j], xs_dis(s, w), 1e-12), "photolysis %d (%s) at %g nm: %.17g, column 3 of its table gives %.17g", i, spname(s), w, rad.photolysis.cross[i][j], xs_dis(s, w));
            if ( outside ) CHECK(rad.photolysis.cross[i][j] == 0.0, "photolysis %d at %g nm, outside its table", i, w);
            if ( branch_ind[i] <= NBRANCH )
                CHECK(close_rel(rad.photolysis.branch[i][j], br_val(s, branch_ind[i]), 1e-12), "branching ratio of photolysis %d (%s, column %d) at %g nm: %.17g, its table gives %.17g",
                      i, spname(s), branch_ind[i], w, rad.photolysis.branch[i][j], br_val(s, branch_ind[i]));
        }
    }
    for ( k=0;k<NCRSAB;++k ) CHECK(rad.absorbers.species[k] == ent_sp[k], "entry %s resolved to species %d, it is %d", entry[k], rad.absorbers.species[k], ent_sp[k]);
    /* the temperature set: per-level tables for that species' entries and photolyses, none for the rest */
    for ( k=0;k<NCRSAB;++k ) {
        const int has = ( k < IRAYLEIGH && ent_sp[k] == s_set );
        CHECK(( rad.absorbers.cross_lev[k] != NULL ) == has, "entry %s: per-level table %s", entry[k], has ? "missing" : "where its species has no temperature set");
        if ( has && rad.absorbers.cross_lev[k] != NULL ) {
            ++nset_ab;
            for ( i=0;i<NLEVEL;++i ) for ( j=0;j<NWAVE13;j+=7 ) {
                const double w = rad.waves[j], wt = ( p_T[i] - T_lo )/( T_hi - T_lo );
                if ( w > W_LO + 1e-6 && w < W_HI - 1e-6 )
                    CHECK(close_rel(rad.absorbers.cross_lev[k][(size_t)i*NWAVE13+j], xs_abs(s_set, w)*((1.0 - wt) + 3.0*wt), 1e-12),
                          "per-level absorption of %s at level %d (%g K), %g nm: %.17g", entry[k], i, p_T[i], w, rad.absorbers.cross_lev[k][(size_t)i*NWAVE13+j]);
            }
        }
    }
    for ( i=0;i<NPHOTO;++i ) {
        const int has = ( gen_photo_species[i] == s_set );
        CHECK(( rad.photolysis.cross_lev[i] != NULL ) == has, "photolysis %d: per-level table %s", i, has ? "missing" : "where its species has no temperature set");
        if ( has && rad.photolysis.cross_lev[i] != NULL ) {
            int l;
            ++nset_ph;
            for ( l=0;l<NLEVEL;++l ) for ( j=0;j<NWAVE13;j+=7 ) {
                const double w = rad.waves[j], wt = ( p_T[l] - T_lo )/( T_hi - T_lo );
                if ( w > W_LO + 1e-6 && w < W_HI - 1e-6 )
                    CHECK(close_rel(rad.photolysis.cross_lev[i][(size_t)l*NWAVE13+j], xs_dis(s_set, w)*((1.0 - wt) + 3.0*wt), 1e-12),
                          "per-level dissociation of photolysis %d at level %d, %g nm", i, l, w);
            }
        }
    }
    Free_Radiation(&rad);

    /* the absorber list with comments is the list */
    expect(call_radiation, "the planted cross-section directory", NULL);
    b.len = 0; buf_add(&b, "# the absorbers, then the scatterers\n");
    for ( k=0;k<NCRSAB;++k ) buf_add(&b, "%s%s", entry[k], k % 4 == 3 ? "   # a trailing comment\n\n" : " ");
    try_text(&f_list, b.s, call_radiation, "absorber list with comments", NULL);

    /* refusals: the list (each variant written from the entries, one of them changed) */
#define LIST_WITH(K, TEXT) do { b.len = 0; for ( k=0;k<NCRSAB;++k ) buf_add(&b, "%s\n", k == (K) ? (TEXT) : entry[k]); } while (0)
    LIST_WITH(0, "Nope");
    try_text(&f_list, b.s, call_radiation, "absorber list: an absorber that is no species", "is not a species of the species list");
    if ( i_ray >= 0 || i_mie >= 0 ) {
        const int ks = i_ray >= 0 ? i_ray : i_mie;
        LIST_WITH(ks, strncmp(entry[ks], "mie/", 4) == 0 ? "mie/Nope" : "rayleigh/Nope");
        try_text(&f_list, b.s, call_radiation, "absorber list: a scatterer that is no species", "is not a species of the species list");
        try_text(&f_list, append(list, entry[0]), call_radiation, "absorber list: an absorber after the scatterers", "the scatterers come last");
        b.len = 0; buf_add(&b, "%s\n", entry[ks]);
        try_text(&f_list, append(list, b.s), call_radiation, "absorber list: one scatterer more than the build", "but the binary was built for");
    }
    LIST_WITH(0, "");
    try_text(&f_list, b.s, call_radiation, "absorber list: one absorber fewer than the build", "but the binary was built for");
    LIST_WITH(0, "An_entry_that_is_much_longer_than_any_entry_of_an_absorber_list_can_be");
    try_text(&f_list, b.s, call_radiation, "absorber list: an entry longer than the reader's buffer", "longer than");
#undef LIST_WITH
    f_list = tmp("no_such_file"); expect(call_radiation, "absorber list: no file", "cannot open"); f_list = cfg.cross_section_list;

    /* refusals: the comma-separated tables (absorption of the first entry; dissociation and
     * branching ratio of the first photolysis) */
    {
        const int sa = s_set;
        const char *pa = xpath("%s/%s_cross_100K.csv", spname(sa)), *sound;
        char *head = "# header\n", big[1 << 19];
        size_t len;
        sound = cross_text(sa, 1.0, 0);
        try_file(pa, edit(sound, "\n150, ", "\n150, much,"), call_radiation, "cross-section table: a word in the absorption column", "column 2 is not a number");
        b.len = 0; buf_add(&b, "%s150.0\n300.0, 1e-20, 1e-21\n600.0, 1e-20, 1e-21\n", head);
        try_file(pa, b.s, call_radiation, "cross-section table: a row with the wavelength only", "the row has fewer than 2 columns");
        b.len = 0; buf_add(&b, "%sshort, 1e-20, 1e-21\n300.0, 1e-20, 1e-21\n600.0, 1e-20, 1e-21\n", head);
        try_file(pa, b.s, call_radiation, "cross-section table: a word for the wavelength", "the wavelength, column 1, is not a number");
        b.len = 0; buf_add(&b, "%s150.0, 1e-20, 1e-21\n", head);
        try_file(pa, b.s, call_radiation, "cross-section table: one row", "fewer than two data rows");
        try_file(pa, "", call_radiation, "cross-section table: an empty file", "is empty");
        b.len = 0; buf_add(&b, "%s150.0, 1e-20 1e-21, 1e-21\n300.0, 1e-20, 1e-21\n", head);
        try_file(pa, b.s, call_radiation, "cross-section table: two numbers in a cell", "column 2 is not a number");
        b.len = 0; buf_add(&b, "%s150.0, , 1e-21\n300.0, 1e-20, 1e-21\n", head);
        try_file(pa, b.s, call_radiation, "cross-section table: a blank cell", "column 2 is not a number");
        len = (size_t)snprintf(big, sizeof(big), "%s", head);
        for ( i=0;i<10001;++i ) len += (size_t)snprintf(big + len, sizeof(big) - len, "%d.5,1e-20,1e-21\n", i + 100);
        try_file(pa, big, call_radiation, "cross-section table: more rows than the reader holds", "has more than 10000 rows");
        memset(big, '1', 1500); memcpy(big, head, strlen(head)); big[1500] = '\0';
        try_file(pa, big, call_radiation, "cross-section table: a line longer than the reader's buffer", "longer than");
        b.len = 0; buf_add(&b, "%s/%s_cross_900K.csv", spname(sa), spname(sa));
        if ( rename(xpath("%s%.0s", b.s), tmp("moved")) == 0 ) {
            expect(call_radiation, "temperature set: a table of the set is not there", "cannot open");
            rename(tmp("moved"), xpath("%s%.0s", b.s));
        }
    }
    if ( NPHOTO > 0 ) {
        const int sp = gen_photo_species[0];
        const char *pc = xpath("%s/%s_cross.csv", spname(sp)), *pb = xpath("%s/%s_branch.csv", spname(sp));
        b.len = 0; buf_add(&b, "# header\n150.0, 1e-20\n300.0, 1e-20, 1e-21\n600.0, 1e-20, 1e-21\n");
        try_file(pc, b.s, call_radiation, "cross-section table: a row without the dissociation column", "the row has fewer than 3 columns");
        b.len = 0; buf_add(&b, "# header\n150.0, 1e-20, none\n300.0, 1e-20, 1e-21\n600.0, 1e-20, 1e-21\n");
        try_file(pc, b.s, call_radiation, "cross-section table: a word in the dissociation column", "column 3 is not a number");
        b.len = 0; buf_add(&b, "# h1\n# h2\n150.0\n300.0,1,1,1,1,1,1,1,1,1\n");
        try_file(pb, b.s, call_radiation, "branching table: a row without the wanted column", "the row has fewer than");
        b.len = 0; buf_add(&b, "# h1\n# h2\n150.0,x,x,x,x,x,x,x,x,x\n300.0,1,1,1,1,1,1,1,1,1\n");
        try_file(pb, b.s, call_radiation, "branching table: a word for a ratio", "is not a number");
        b.len = 0; buf_add(&b, "# h1\n");
        try_file(pb, b.s, call_radiation, "branching table: one header line where there are two", "is empty");
        /* the two header lines are skipped whatever they hold: numbers there are not rows */
        b.len = 0; buf_add(&b, "1,2,2,2,2,2,2,2,2,2\n2,2,2,2,2,2,2,2,2,2\n%s", strchr(strchr(branch_text(sp), '\n') + 1, '\n') + 1);
        try_file(pb, b.s, call_radiation, "branching table: header lines that look like rows", NULL);
    }
    /* refusals: the scatterer files */
    if ( i_ray >= 0 ) {
        const char *pr = xpath("rayleigh/%s_scat.txt%.0s", spname(ent_sp[i_ray]));
        try_file(pr, "150.0 much\n300.0 1e-27\n", call_radiation, "scatterer file: a word for the cross section", "the cross section is not a number");
        try_file(pr, "short 1e-27\n300.0 1e-27\n", call_radiation, "scatterer file: a word for the wavelength", "the wavelength is not a number");
        try_file(pr, "150.0\n300.0 1e-27\n", call_radiation, "scatterer file: a line without a cross section", "a line without a cross section");
        try_file(pr, "# only one row\n150.0 1e-27\n", call_radiation, "scatterer file: one row", "fewer than two data lines");
    }
    if ( i_mie >= 0 ) {
        const char *pm = xpath("mie/%s_scat.txt%.0s", spname(ent_sp[i_mie]));
        try_file(pm, "150.0 1e-9\n300.0 1e-9 0.7\n", call_radiation, "mie file: a line without the asymmetry factor", "needs a third column");
        try_file(pm, "150.0 1e-9 1.5\n300.0 1e-9 0.7\n", call_radiation, "mie file: an asymmetry factor of 1.5", "outside [-1, 1]");
        try_file(pm, "150.0 1e-9 forward\n300.0 1e-9 0.7\n", call_radiation, "mie file: a word for the asymmetry factor", "the asymmetry factor is not a number");
    }
    /* refusals: the stellar flux and the index */
    try_text(&f_flux, "# one row\n100.0 1.0\n", call_radiation, "stellar flux: one row", "fewer than two data lines");
    try_text(&f_flux, "100.0 bright\n200.0 1.0\n", call_radiation, "stellar flux: a word for the flux", "expected two numbers");
    {
        const char *pi = xpath("temperatures.txt%.0s%.0s", "");
        b.len = 0; buf_add(&b, "%s 100\n", spname(s_set));
        try_file(pi, b.s, call_radiation, "cross-section index: a set of one temperature", "needs at least two temperatures");
        b.len = 0; buf_add(&b, "%s 900 100\n", spname(s_set));
        try_file(pi, b.s, call_radiation, "cross-section index: temperatures that do not increase", "temperatures must increase");
        b.len = 0; buf_add(&b, "%s 100 warm\n", spname(s_set));
        try_file(pi, b.s, call_radiation, "cross-section index: a word for a temperature", "is not a positive integer");
        b.len = 0; buf_add(&b, "%s 100 900\n%s 100 900\n", spname(s_set), spname(s_set));
        try_file(pi, b.s, call_radiation, "cross-section index: a species twice", "listed twice");
        try_file(pi, "# no temperature sets\n", call_radiation, "cross-section index: no sets", NULL);
        if ( rename(pi, tmp("moved")) == 0 ) {
            expect(call_radiation, "cross-section index: no index file", "cannot open the cross-section index");
            rename(tmp("moved"), pi);
        }
    }
    printf("test_readers: 6. the radiation scheme's readers on a planted cross-section directory: %d entries of the shipped list and "
           "%d photolyses on the grid within 1e-12 (absorption = column 2, dissociation = column 3, each branching ratio its column), "
           "a temperature set (%d absorber and %d photolysis tables per level), comments in the list and the tables; their refusals\n",
           NCRSAB, NPHOTO, nset_ab, nset_ph);

    /* clean the directory */
    for ( s=0;s<NSPEC;++s ) {
        remove(xpath("%s/%s_cross.csv", spname(s))); remove(xpath("%s/%s_branch.csv", spname(s)));
        remove(xpath("%s/%s_cross_100K.csv", spname(s))); remove(xpath("%s/%s_cross_900K.csv", spname(s)));
        remove(xpath("rayleigh/%s_scat.txt%.0s", spname(s))); remove(xpath("mie/%s_scat.txt%.0s", spname(s)));
        rmdir(xpath("%s%.0s", spname(s)));
    }
    remove(xpath("temperatures.txt%.0s%.0s", ""));
    rmdir(xpath("rayleigh%.0s%.0s", "")); rmdir(xpath("mie%.0s%.0s", "")); rmdir(xdir);
    free(list);
}

int main(int argc, char **argv)
{
    static const char *made[] = { "case.txt", "prim.txt", "net_c.txt", "special_c.txt", "alt.txt", "prof.txt", "out_00001.csv",
                                  "out_00002.csv", "state_rev.csv", "top.txt", "bot.txt", "vmr.txt", "flux.txt", "moved", "quiet.log" };
    int i, j;

    if ( argc != 2 ) { fprintf(stderr, "usage: %s config.ini\n", argv[0]); return 2; }
    make_tmpdir("test_readers");

    quiet_begin();
    Read_Config(argv[1], &cfg);
    f_species = cfg.species_names; f_network = cfg.reactions; f_special = cfg.special_reactions;
    Check_Network_Hash(cfg.species_names, cfg.reactions, cfg.file);
    Read_Species_Names(cfg.species_names, spc_var_names, spc_fix_names);
    Read_Network(cfg.reactions, react_names, A0_2B, B0_2B, C0_2B, A0_3B, B0_3B, C0_3B, Ainf_3B, Binf_3B, Cinf_3B, branch_ind);
    quiet_end();

    /* the planted atmosphere and state */
    for ( i=0;i<NLEVEL;++i ) {
        p_alt[i] = 2.0e5*i + 1.0e4*(i % 3);
        p_P[i]   = 9.0e7*exp(-0.25*i);
        p_T[i]   = 730.0 - 9.5*i*56.0/( NLEVEL > 1 ? NLEVEL - 1 : 1 ) + (i % 2);
        p_K[i]   = 1.0e4 + 250.0*i*i;
        for ( j=0;j<NVAR;++j ) p_var[i*NVAR+j] = pow(10.0, 3.0 + 12.0*rnd());
        for ( j=0;j<NFIX;++j ) p_fix[i*NFIX+j] = pow(10.0, 15.0 + 4.0*rnd());
    }

    test_primitives();
    test_network_files();
    test_atmosphere();
    test_state();
    test_boundary();
    test_radiation_readers();

    for ( i=0;i<(int)(sizeof(made)/sizeof(made[0]));++i ) remove(tmp(made[i]));
    rmdir(tmpdir);
    printf("test_readers: %d checks, among them %d defective inputs that must stop a run and %d sound ones that must be read\n",
           ncheck, nrefused, nsound);
    if ( nfail ) { printf("test_readers: %d checks FAILED\n", nfail); return 1; }
    printf("test_readers: all checks passed\n");
    return 0;
}
