/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.
 * text_input.c : the strict primitives the readers of the run inputs share
 *
 * See headers/text_input.h and docs/adr/0018. Nothing here knows what a file means; the readers
 * that do are in initialize.c (the network, the atmosphere, the state, the boundary files),
 * radiation.c (the stellar flux, the absorber list, the cross sections) and cloud.c (the SVP
 * curves, the nuclei profile, the solution tables).
 _._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "headers/text_input.h"

int Text_Line_Is_Empty( const char *line )
{
    const char *s = line;
    while ( *s==' ' || *s=='\t' ) ++s;
    return ( *s=='\0' || *s=='\n' || *s=='\r' || *s=='#' );
}

char *Text_Get_Line( FILE *fp, char *buf, size_t n, int *lineno, const char *path )
{
    if ( fgets(buf, (int)n, fp) == NULL ) return NULL;
    (*lineno)++;
    if ( strchr(buf, '\n') == NULL && !feof(fp) ) {
        printf("\nFATAL: %s line %d: the line is longer than %d characters\n", path, *lineno, (int)n - 2);
        exit(EXIT_FAILURE);
    }
    return buf;
}

char *Text_Next_Line( FILE *fp, char *buf, size_t n, int *lineno, const char *path )
{
    while ( Text_Get_Line(fp, buf, n, lineno, path) != NULL ) {
        char *s = buf;
        if ( Text_Line_Is_Empty(buf) ) continue;
        while ( *s==' ' || *s=='\t' ) ++s;
        return s;
    }
    return NULL;
}

int Text_Number( const char *cell, double *value )
{
    char   *end;
    double  v;
    const char *s = cell;
    if ( s == NULL ) return 0;
    while ( *s==' ' || *s=='\t' ) ++s;
    v = strtod(s, &end);
    if ( end == s ) return 0;
    while ( *end==' ' || *end=='\t' || *end=='\r' || *end=='\n' ) ++end;
    if ( *end != '\0' ) return 0;
    if ( !isfinite(v) ) return 0;
    *value = v;
    return 1;
}

int Text_Next_Token( FILE *fp, char *tok, size_t n, int *lineno, const char *path )
{
    int    ch;
    size_t len = 0;
    /* blanks, line ends and comments before the token */
    for (;;) {
        ch = fgetc(fp);
        if ( ch == EOF ) return 0;
        if ( ch == '\n' ) { if ( lineno != NULL ) (*lineno)++; continue; }
        if ( ch == ' ' || ch == '\t' || ch == '\r' ) continue;
        if ( ch == '#' ) {
            while ( (ch = fgetc(fp)) != EOF && ch != '\n' ) { }
            if ( ch == EOF ) return 0;
            if ( lineno != NULL ) (*lineno)++;
            continue;
        }
        break;
    }
    /* the token: up to a blank, a line end or a comment */
    for (;;) {
        if ( len + 1 >= n ) {
            tok[len] = '\0';
            printf("\nFATAL: %s", path);
            if ( lineno != NULL ) printf(" line %d", *lineno);
            printf(": the entry starting with '%s' is longer than %d characters\n", tok, (int)n - 1);
            exit(EXIT_FAILURE);
        }
        tok[len++] = (char)ch;
        ch = fgetc(fp);
        if ( ch == EOF ) break;
        if ( ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n' || ch == '#' ) { ungetc(ch, fp); break; }
    }
    tok[len] = '\0';
    return 1;
}

static char *trim_cell( char *s )
{
    while ( *s==' ' || *s=='\t' || *s=='\n' || *s=='\r' ) ++s;
    size_t n = strlen(s);
    while ( n > 0 && (s[n-1]==' ' || s[n-1]=='\t' || s[n-1]=='\n' || s[n-1]=='\r') ) s[--n] = '\0';
    return s;
}

/* The body is the reader cloud.c had as read_numeric_rows until 2026-11-18, with its messages;
 * the header lines are new. */
int Read_Numeric_Rows_After( const char *fname, int nheader, int ncol, int maxrows, double *data, const char *what )
{
    FILE *fp = fopen(fname, "r");
    if ( fp == NULL ) { printf("\nFATAL: cannot open %s (%s)\n", fname, what); exit(EXIT_FAILURE); }
    char line[4096];
    int  lineno = 0, nrow = 0, c;
    while ( fgets(line, sizeof(line), fp) != NULL ) {
        lineno++;
        if ( lineno <= nheader ) continue;
        char *s = line;
        while ( *s==' ' || *s=='\t' ) ++s;
        if ( *s=='\0' || *s=='\n' || *s=='\r' || *s=='#' ) continue;
        if ( nrow >= maxrows ) {
            printf("\nFATAL: %s line %d: more than %d rows (%s)\n", fname, lineno, maxrows, what);
            exit(EXIT_FAILURE);
        }
        for ( c=0;c<ncol;++c ) {
            char *end;
            while ( *s==' ' || *s=='\t' ) ++s;
            data[nrow*ncol + c] = strtod(s, &end);
            if ( end == s ) {
                printf("\nFATAL: %s line %d: expected %d numbers per row (%s), column %d is not a number\n",
                       fname, lineno, ncol, what, c+1);
                exit(EXIT_FAILURE);
            }
            s = end;
        }
        s = trim_cell(s);
        if ( *s != '\0' && *s != '#' ) {
            printf("\nFATAL: %s line %d: expected %d numbers per row (%s), found extra text '%s'\n",
                   fname, lineno, ncol, what, s);
            exit(EXIT_FAILURE);
        }
        nrow++;
    }
    fclose(fp);
    return nrow;
}

int Read_Numeric_Rows( const char *fname, int ncol, int maxrows, double *data, const char *what )
{
    return Read_Numeric_Rows_After(fname, 0, ncol, maxrows, data, what);
}
