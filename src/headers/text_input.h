#ifndef SNAPE_TEXT_INPUT_H
#define SNAPE_TEXT_INPUT_H

#include <stdio.h>

/* The strict primitives the readers of the run inputs share (docs/adr/0018, 2026-11-18). Every
 * reader stays in the module that uses what it reads (the network and the atmosphere in
 * initialize.c, the cross sections in radiation.c, the cloud inputs in cloud.c); what they have
 * in common is here, so that one rule holds in every text input:
 *   - a blank line and a line whose first non-blank character is '#' hold nothing;
 *   - a cell that must be a number is a number and nothing else, or the run stops with the file
 *     and the line;
 *   - a line that does not fit the reader's buffer stops the run instead of being read in pieces.
 * Any problem is fatal: the functions print "FATAL: <file> line <n>: ..." and exit, as every
 * reader of the model does. */

/* 1 if the line holds nothing to read: blank, or a '#' comment. */
int   Text_Line_Is_Empty( const char *line );

/* Read the next line of fp into buf (n characters), whatever it holds; *lineno is advanced.
 * Returns buf, or NULL at the end of the file. A line longer than the buffer is fatal. */
char *Text_Get_Line( FILE *fp, char *buf, size_t n, int *lineno, const char *path );

/* The next line of fp that holds something (blank lines and '#' comments skipped), in buf;
 * *lineno counts every line read. Returns a pointer to its first non-blank character, or NULL at
 * the end of the file. A line longer than the buffer is fatal. */
char *Text_Next_Line( FILE *fp, char *buf, size_t n, int *lineno, const char *path );

/* A whole cell as one number: blanks, a finite number as strtod reads it, then nothing but
 * blanks, CR or LF. Returns 1 and sets *value; 0 for an empty cell, text, a number followed by
 * text, nan or inf (*value is then untouched). */
int   Text_Number( const char *cell, double *value );

/* The next blank-separated token of fp, for the inputs that are lists of words or numbers
 * without a row structure (the altitude grid, the absorber list); a '#' starts a comment that
 * runs to the end of its line. *lineno, if not NULL, follows the line the token is on (start it
 * at 1). Returns 1 with the token in tok, 0 at the end of the file; a token of n characters or
 * more is fatal. */
int   Text_Next_Token( FILE *fp, char *tok, size_t n, int *lineno, const char *path );

/* A text file of numeric rows: blank lines and '#' comments ignored, every other line must hold
 * exactly ncol numbers (a '#' comment may follow them). The first nheader lines are skipped
 * whatever they hold. Returns the number of rows read into data[row*ncol + column] (at most
 * maxrows; more is fatal). what names the content in the messages. */
int   Read_Numeric_Rows_After( const char *fname, int nheader, int ncol, int maxrows, double *data, const char *what );

/* The same without header lines (the nuclei profile and the solution tables of cloud.c). */
int   Read_Numeric_Rows( const char *fname, int ncol, int maxrows, double *data, const char *what );

#endif /* SNAPE_TEXT_INPUT_H */
