/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.
 * config.c : run configuration (config.ini) reader
 *
 * THE ONE READER of a run configuration (docs/adr/0003 as amended on 2026-11-18): the binary
 * reads it here, and the kernel generator gets the five build inputs from tools/build_inputs, a
 * helper that is this file with a main of ten lines. Until that day tools/gen_snape_kernels.py
 * had a parser of its own that mirrored this one line for line, and its own copy of the key
 * list and of the value rules. A key is added HERE and nowhere else: its field in RunConfig
 * (config.h), its row in schema[] below, and, if it is of a new kind, its value rule in
 * Parse_Config; a rule that ties two keys together goes at the end of Parse_Config.
 *
 * Syntax:
 *   [section] headers; key = value; '#' or ';' starts a comment either at the start of a line
 *   or after a value when preceded by whitespace; whitespace around keys and values is trimmed;
 *   no quotes, no ~ or $VAR expansion. Section and key names are case-sensitive.
 * Strictness: every key of the schema is required; a missing, unknown or duplicate key or
 *   section, an empty value, a value outside 0/1 for a switch, a cloud scheme other than
 *   'none', '0' or '1', a relaxation rate that is not a positive number, a slant angle outside
 *   [0, 90) degrees, a diurnal factor outside (0, 1] or a bottom albedo outside [0, 1] is fatal
 *   with file:line. relaxation_species is kept as the trimmed text ('none' or a list of species
 *   separated by commas or blanks); Read_Cloud checks every entry against the network's
 *   condensible pairs (docs/adr/0010). There are no
 *   defaults, so a misspelled key can never fall back to the shipped layout.
 * Paths: relative paths are resolved against the directory containing the configuration file.
 *   Input files must exist; cross_section_dir and solution_dir must be directories; output_dir
 *   is created.
 _._._._._._._._._._._._._._._._._._._._._.*/

#define _XOPEN_SOURCE 700   /* realpath */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <errno.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <math.h>

#include "headers/config.h"

enum { K_FILE, K_DIR_IN, K_DIR_OUT, K_BOOL, K_SCHEME, K_RATE, K_ANGLE, K_FACTOR, K_ALBEDO, K_TEXT };

typedef struct
{
    const char  *section;
    const char  *key;
    size_t      off;        /* offset of the field in RunConfig */
    int         kind;
    int         lineno;     /* line the key was read on; 0 = not seen yet */
} CfgKey;

static CfgKey schema[] = {
    { "network",    "species_names",      offsetof(RunConfig, species_names),      K_FILE,    0 },
    { "network",    "reactions",          offsetof(RunConfig, reactions),          K_FILE,    0 },
    { "network",    "special_reactions",  offsetof(RunConfig, special_reactions),  K_FILE,    0 },
    { "atmosphere", "altitude",           offsetof(RunConfig, altitude),           K_FILE,    0 },
    { "atmosphere", "profile",            offsetof(RunConfig, profile),            K_FILE,    0 },
    { "atmosphere", "initial_state",      offsetof(RunConfig, initial_state),      K_FILE,    0 },
    { "boundary",   "top_flux",           offsetof(RunConfig, top_flux),           K_FILE,    0 },
    { "boundary",   "bottom_flux",        offsetof(RunConfig, bottom_flux),        K_FILE,    0 },
    { "boundary",   "bottom_vmr",         offsetof(RunConfig, bottom_vmr),         K_FILE,    0 },
    { "radiation",  "stellar_flux",       offsetof(RunConfig, stellar_flux),       K_FILE,    0 },
    { "radiation",  "cross_section_list", offsetof(RunConfig, cross_section_list), K_FILE,    0 },
    { "radiation",  "cross_section_dir",  offsetof(RunConfig, cross_section_dir),  K_DIR_IN,  0 },
    { "radiation",  "slant_angle",        offsetof(RunConfig, slant_angle),        K_ANGLE,   0 },
    { "radiation",  "diurnal_factor",     offsetof(RunConfig, diurnal_factor),     K_FACTOR,  0 },
    { "radiation",  "bottom_albedo",      offsetof(RunConfig, bottom_albedo),      K_ALBEDO,  0 },
    { "output",     "dir",                offsetof(RunConfig, output_dir),         K_DIR_OUT, 0 },
    { "run",        "reset_time_elapsed", offsetof(RunConfig, reset_time_elapsed), K_BOOL,    0 },
    { "cloud",      "scheme",             offsetof(RunConfig, cloud_scheme),       K_SCHEME,  0 },
    { "cloud",      "svp",                offsetof(RunConfig, svp),                K_FILE,    0 },
    { "cloud",      "relaxation_rate",    offsetof(RunConfig, cloud_rate),         K_RATE,    0 },
    { "cloud",      "relaxation_species", offsetof(RunConfig, relaxation_species), K_TEXT,    0 },
    { "cloud",      "ccn",                offsetof(RunConfig, ccn),                K_FILE,    0 },
    { "cloud",      "solution_dir",       offsetof(RunConfig, solution_dir),       K_DIR_IN,  0 },
};
#define NSCHEMA ((int)(sizeof(schema)/sizeof(schema[0])))

static void cfg_fatal( const char *file, int lineno, const char *fmt, const char *a1, const char *a2 )
{
    printf("\nFATAL: %s line %d: ", file, lineno);
    printf(fmt, a1, a2);
    printf("\n");
    exit(EXIT_FAILURE);
}

/* Trim leading/trailing blanks in place; returns the start of the trimmed string. */
static char *trim( char *s )
{
    while ( *s==' ' || *s=='\t' ) ++s;
    size_t n = strlen(s);
    while ( n > 0 && (s[n-1]==' ' || s[n-1]=='\t' || s[n-1]=='\n' || s[n-1]=='\r') ) s[--n] = '\0';
    return s;
}

/* Cut a '#' or ';' comment: at the start of the line, or preceded by a blank. */
static void strip_comment( char *s )
{
    char *p;
    for ( p = s; *p; ++p ) {
        if ( (*p=='#' || *p==';') && (p==s || p[-1]==' ' || p[-1]=='\t') ) { *p = '\0'; return; }
    }
}

static int section_known( const char *name )
{
    int i;
    for ( i=0;i<NSCHEMA;++i ) if ( strcmp(schema[i].section, name)==0 ) return 1;
    return 0;
}

/* mkdir -p */
static void mkdir_p( const char *path )
{
    char tmp[CFG_PATH_MAX];
    char *p;
    snprintf(tmp, sizeof(tmp), "%s", path);
    for ( p = tmp+1; *p; ++p ) {
        if ( *p=='/' ) {
            *p = '\0';
            if ( mkdir(tmp, 0755) != 0 && errno != EEXIST ) {
                printf("\nFATAL: cannot create directory %s: %s\n", tmp, strerror(errno));
                exit(EXIT_FAILURE);
            }
            *p = '/';
        }
    }
    if ( mkdir(tmp, 0755) != 0 && errno != EEXIST ) {
        printf("\nFATAL: cannot create directory %s: %s\n", tmp, strerror(errno));
        exit(EXIT_FAILURE);
    }
}

static int is_dir( const char *path )
{
    struct stat st;
    return stat(path, &st)==0 && S_ISDIR(st.st_mode);
}

void Parse_Config( const char *path, RunConfig *cfg )
{
    FILE    *fp;
    char    line[CFG_PATH_MAX + 256];
    char    section[128] = "";
    int     lineno = 0, i;

    memset(cfg, 0, sizeof(*cfg));
    for ( i=0;i<NSCHEMA;++i ) schema[i].lineno = 0;

    /* Absolute location of the file, and its directory for relative paths. */
    if ( realpath(path, cfg->file) == NULL ) {
        printf("\nFATAL: cannot open run configuration '%s': %s\n", path, strerror(errno));
        exit(EXIT_FAILURE);
    }
    snprintf(cfg->dir, sizeof(cfg->dir), "%s", cfg->file);
    {
        char *slash = strrchr(cfg->dir, '/');
        if ( slash == cfg->dir ) slash[1] = '\0'; else *slash = '\0';
    }

    fp = fopen(cfg->file, "r");
    if ( fp == NULL ) {
        printf("\nFATAL: cannot open run configuration %s: %s\n", cfg->file, strerror(errno));
        exit(EXIT_FAILURE);
    }

    while ( fgets(line, sizeof(line), fp) != NULL ) {
        lineno++;
        if ( strchr(line, '\n') == NULL && !feof(fp) )
            cfg_fatal(cfg->file, lineno, "line longer than %s characters", "4096", "");
        strip_comment(line);
        char *s = trim(line);
        if ( *s == '\0' ) continue;

        if ( *s == '[' ) {
            char *end = strchr(s, ']');
            if ( end == NULL || *trim(end+1) != '\0' )
                cfg_fatal(cfg->file, lineno, "malformed section header '%s'", s, "");
            *end = '\0';
            char *name = trim(s+1);
            if ( !section_known(name) )
                cfg_fatal(cfg->file, lineno, "unknown section [%s]", name, "");
            snprintf(section, sizeof(section), "%s", name);
            continue;
        }

        char *eq = strchr(s, '=');
        if ( eq == NULL )
            cfg_fatal(cfg->file, lineno, "expected 'key = value', got '%s'", s, "");
        *eq = '\0';
        char *key   = trim(s);
        char *value = trim(eq+1);
        if ( section[0] == '\0' )
            cfg_fatal(cfg->file, lineno, "key '%s' before any [section] header", key, "");
        if ( *key == '\0' )
            cfg_fatal(cfg->file, lineno, "empty key%s", "", "");

        CfgKey *k = NULL;
        for ( i=0;i<NSCHEMA;++i ) {
            if ( strcmp(schema[i].section, section)==0 && strcmp(schema[i].key, key)==0 ) { k = &schema[i]; break; }
        }
        if ( k == NULL )
            cfg_fatal(cfg->file, lineno, "unknown key '%s' in section [%s]", key, section);
        if ( k->lineno != 0 )
            cfg_fatal(cfg->file, lineno, "duplicate key '%s' in section [%s]", key, section);
        if ( *value == '\0' )
            cfg_fatal(cfg->file, lineno, "empty value for '%s' in section [%s]", key, section);
        k->lineno = lineno;

        if ( k->kind == K_BOOL ) {
            int *dst = (int*)((char*)cfg + k->off);
            if      ( strcmp(value, "0")==0 ) *dst = 0;
            else if ( strcmp(value, "1")==0 ) *dst = 1;
            else cfg_fatal(cfg->file, lineno, "'%s' must be 0 or 1, got '%s'", key, value);
        } else if ( k->kind == K_SCHEME ) {
            int *dst = (int*)((char*)cfg + k->off);
            if      ( strcmp(value, "none")==0 ) *dst = CLOUD_SCHEME_NONE;
            else if ( strcmp(value, "0")==0 )    *dst = 0;
            else if ( strcmp(value, "1")==0 )    *dst = 1;
            else cfg_fatal(cfg->file, lineno, "'%s' must be none, 0 or 1, got '%s'", key, value);
        } else if ( k->kind == K_RATE ) {
            double *dst = (double*)((char*)cfg + k->off);
            char *end;
            *dst = strtod(value, &end);
            if ( *end != '\0' || !isfinite(*dst) || *dst <= 0.0 )
                cfg_fatal(cfg->file, lineno, "'%s' must be a positive number (s-1), got '%s'", key, value);
        } else if ( k->kind == K_ANGLE ) {
            double *dst = (double*)((char*)cfg + k->off);
            char *end;
            *dst = strtod(value, &end);
            if ( *end != '\0' || !isfinite(*dst) || *dst < 0.0 || *dst >= 90.0 )
                cfg_fatal(cfg->file, lineno, "'%s' must be a number of degrees in [0, 90), got '%s'", key, value);
        } else if ( k->kind == K_FACTOR ) {
            double *dst = (double*)((char*)cfg + k->off);
            char *end;
            *dst = strtod(value, &end);
            if ( *end != '\0' || !isfinite(*dst) || *dst <= 0.0 || *dst > 1.0 )
                cfg_fatal(cfg->file, lineno, "'%s' must be a number in (0, 1], got '%s'", key, value);
        } else if ( k->kind == K_ALBEDO ) {
            double *dst = (double*)((char*)cfg + k->off);
            char *end;
            *dst = strtod(value, &end);
            if ( *end != '\0' || !isfinite(*dst) || *dst < 0.0 || *dst > 1.0 )
                cfg_fatal(cfg->file, lineno, "'%s' must be a number in [0, 1], got '%s'", key, value);
        } else if ( k->kind == K_TEXT ) {
            char *dst = (char*)cfg + k->off;
            if ( snprintf(dst, CFG_PATH_MAX, "%s", value) >= CFG_PATH_MAX )
                cfg_fatal(cfg->file, lineno, "value of '%s' is too long", key, "");
        } else {
            char *dst = (char*)cfg + k->off;
            int n = ( value[0] == '/' ) ? snprintf(dst, CFG_PATH_MAX, "%s", value)
                                        : snprintf(dst, CFG_PATH_MAX, "%s/%s", cfg->dir, value);
            if ( n < 0 || n >= CFG_PATH_MAX )
                cfg_fatal(cfg->file, lineno, "resolved path for '%s' is too long", key, "");
        }
    }
    fclose(fp);

    /* Every key is required. */
    for ( i=0;i<NSCHEMA;++i ) {
        if ( schema[i].lineno == 0 ) {
            printf("\nFATAL: %s: missing key '%s' in section [%s]\n", cfg->file, schema[i].key, schema[i].section);
            exit(EXIT_FAILURE);
        }
    }

    /* (A rule that ties two keys together belongs here. The working model has none.) */
}

/* The files of a configuration that Parse_Config has just read (the line numbers of the
 * messages are that parse's): every input file must open, the two input directories must be
 * directories, the output directory is created. */
void Check_Config_Files( const RunConfig *cfg )
{
    int i;

    /* Existence checks, reported with the key that named the path. */
    for ( i=0;i<NSCHEMA;++i ) {
        const char *p = (const char*)cfg + schema[i].off;
        if ( schema[i].kind == K_FILE ) {
            FILE *t = fopen(p, "r");
            if ( t == NULL ) {
                printf("\nFATAL: %s line %d: [%s] %s = %s: %s\n",
                       cfg->file, schema[i].lineno, schema[i].section, schema[i].key, p, strerror(errno));
                exit(EXIT_FAILURE);
            }
            fclose(t);
        } else if ( schema[i].kind == K_DIR_IN ) {
            if ( !is_dir(p) ) {
                printf("\nFATAL: %s line %d: [%s] %s = %s: not a directory\n",
                       cfg->file, schema[i].lineno, schema[i].section, schema[i].key, p);
                exit(EXIT_FAILURE);
            }
        } else if ( schema[i].kind == K_DIR_OUT ) {
            mkdir_p(p);
            if ( !is_dir(p) ) {
                printf("\nFATAL: %s line %d: [%s] %s = %s: not a directory\n",
                       cfg->file, schema[i].lineno, schema[i].section, schema[i].key, p);
                exit(EXIT_FAILURE);
            }
        }
    }
}

void Read_Config( const char *path, RunConfig *cfg )
{
    Parse_Config(path, cfg);
    Check_Config_Files(cfg);
}

void Print_Config( const RunConfig *cfg )
{
    int i;
    printf("\nRun configuration: %s\n", cfg->file);
    for ( i=0;i<NSCHEMA;++i ) {
        char sec[64];
        snprintf(sec, sizeof(sec), "[%s]", schema[i].section);
        if ( schema[i].kind == K_BOOL )
            printf("  %-12s %-20s = %d\n", sec, schema[i].key, *(const int*)((const char*)cfg + schema[i].off));
        else if ( schema[i].kind == K_SCHEME ) {
            int v = *(const int*)((const char*)cfg + schema[i].off);
            if ( v == CLOUD_SCHEME_NONE ) printf("  %-12s %-20s = none\n", sec, schema[i].key);
            else                          printf("  %-12s %-20s = %d\n", sec, schema[i].key, v);
        }
        else if ( schema[i].kind == K_RATE || schema[i].kind == K_ANGLE || schema[i].kind == K_FACTOR
                  || schema[i].kind == K_ALBEDO )
            printf("  %-12s %-20s = %g\n", sec, schema[i].key, *(const double*)((const char*)cfg + schema[i].off));
        else
            printf("  %-12s %-20s = %s\n", sec, schema[i].key, (const char*)cfg + schema[i].off);
    }
}
