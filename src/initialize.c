/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.

* File Name : Initialize.c

* Creation Date : 18-10-2024

* Last Modified : Wed 27 Nov 2024 10:17:50 AM CET

* Created By :

* Purpose :

_._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <strings.h>     /* strncasecmp */

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/structs_integ.h"

// Use linear spline interpolation function and function to look up the species index
#include "headers/utils.h"
#include "headers/network_generated.h"
#include "headers/text_input.h"
#include "headers/initialize.h"

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// The readers of the network, the atmosphere, the state and the boundary files
// (docs/adr/0018, 2026-11-18): one function per kind of file, each taking the path it reads and
// what it fills, so that a test or a tool can call the one it needs. Until that day they were
// one routine, Initialize, with 25 parameters and the whole run configuration.
// Notes:
// 1. The species list and the network file are parsed with the same rules as
//    tools/gen_snape_kernels.py (blank lines and '#' comments ignored, reaction lines classified
//    by their columns). Any count that disagrees with Parameters.h is fatal: run `make generate`.
// 2. Every reader is strict: what it cannot read as what it expects stops the run with the file
//    and, where there are lines, the line (headers/text_input.h has the shared rules). A blank
//    line and a line starting with '#' hold nothing, in every file.
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


/* 64-bit FNV-1a of a file's bytes, continuing from h (same algorithm as the generator). */
static unsigned long long fnv1a64_file( const char *path, unsigned long long h ){
    FILE *fp = fopen(path, "rb");
    if ( fp == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    int ch;
    while ( (ch = fgetc(fp)) != EOF ) {
        h ^= (unsigned long long)(unsigned char)ch;
        h *= 0x100000001b3ULL;
    }
    fclose(fp);
    return h;
}

//==============================================================================================
// Staleness guard: network_generated.h hard-codes the species and reaction positions of the
// species list and the network file. If either changed without regenerating the header, every
// generated index is silently wrong, so hash the same bytes, in the same order, as
// tools/gen_snape_kernels.py and abort on mismatch. config_file is named in the message only.
//==============================================================================================
void Check_Network_Hash( const char *species_file, const char *network_file, const char *config_file )
{
    unsigned long long h = 0xcbf29ce484222325ULL;
    h = fnv1a64_file(species_file, h);
    h = fnv1a64_file(network_file, h);
    if ( h != SNAPE_NETWORK_HASH ) {
        printf("\nFATAL: src/headers/network_generated.h was not generated from the network files named by\n"
               "       this run configuration:\n"
               "         %s\n"
               "         %s\n"
               "       input hash = 0x%016llx, generated for = 0x%016llx.\n"
               "       Rebuild with this configuration: `make CONFIG=%s`.\n",
               species_file, network_file, h, (unsigned long long)SNAPE_NETWORK_HASH, config_file);
        exit(EXIT_FAILURE);
    }
}

//==============================================================================================
// The species list.
//==============================================================================================
/* Layout (same as the 3-D model): a "variable species:" header followed by the NVAR variable
 * species, then a "fixed species:" header followed by the NFIX fixed species, one name per
 * line. Blank lines and '#' comments are ignored. Variable species get indices 0..NVAR-1 and
 * fixed species NVAR..NSPEC-1 in file order. */
void Read_Species_Names(
        const char *path,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM]
){
    FILE    *fp_spnm;   /* File containing names of species */
    int i;

    fp_spnm = fopen(path, "r");
    if ( fp_spnm == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    {
        char line[256], name[256];
        int  lineno = 0, nvar_read = 0, nfix_read = 0;
        int  mode = 0;  /* 0: before any header, 1: variable block, 2: fixed block */
        while ( fgets(line, sizeof(line), fp_spnm) != NULL ) {
            lineno++;
            char *s = line;
            while ( *s==' ' || *s=='\t' ) ++s;
            if ( *s=='\0' || *s=='\n' || *s=='\r' || *s=='#' ) continue;
            if ( strncasecmp(s, "variable species", 16) == 0 ) { mode = 1; continue; }
            if ( strncasecmp(s, "fixed species",    13) == 0 ) { mode = 2; continue; }
            if ( sscanf(s, "%255s", name) != 1 ) continue;
            if ( strlen(name) >= MLSPCNM ) {
                printf("\nFATAL: %s line %d: name '%s' is longer than MLSPCNM-1=%d\n",
                        path, lineno, name, MLSPCNM-1);
                exit(EXIT_FAILURE);
            }
            if ( mode == 1 ) {
                if ( nvar_read >= NVAR ) {
                    printf("\nFATAL: %s: more than NVAR=%d variable species (line %d); run `make generate`\n", path, NVAR, lineno);
                    exit(EXIT_FAILURE);
                }
                strcpy(spc_var_names[nvar_read++], name);
            } else if ( mode == 2 ) {
                if ( nfix_read >= NFIX ) {
                    printf("\nFATAL: %s: more than NFIX=%d fixed species (line %d); run `make generate`\n", path, NFIX, lineno);
                    exit(EXIT_FAILURE);
                }
                strcpy(spc_fix_names[nfix_read++], name);
            } else {
                printf("\nFATAL: %s line %d: '%s' appears before a 'variable species:' or 'fixed species:' header\n", path, lineno, name);
                exit(EXIT_FAILURE);
            }
        }
        fclose(fp_spnm);
        if ( nvar_read != NVAR || nfix_read != NFIX ) {
            printf("\nFATAL: %s has %d variable and %d fixed species, but Parameters.h has NVAR=%d, NFIX=%d; run `make generate`\n",
                    path, nvar_read, nfix_read, NVAR, NFIX);
            exit(EXIT_FAILURE);
        }
        if ( strcmp(spc_fix_names[INDSPCM], "M") != 0 ) {
            printf("\nFATAL: fixed species at INDSPCM=%d is '%s', not 'M'; run `make generate`\n", INDSPCM, spc_fix_names[INDSPCM]);
            exit(EXIT_FAILURE);
        }
    }
    printf("\nVariable species:\n\t");
    for( i=0;i<NVAR;++i ){ printf("%s  ", spc_var_names[i]); }
    printf("\nFixed species:\n\t");
    for( i=0;i<NFIX;++i ){ printf("%s  ", spc_fix_names[i]); }
}

//==============================================================================================
// The reaction network: names and coefficients.
//==============================================================================================
/* Each reaction line is "<id> [ formula ] <columns>"; blank lines and '#' comments are
 * ignored anywhere. The columns after ']' classify the line (same rules as
 * tools/gen_snape_kernels.py): 3 numbers = two-body (A B C), 6 numbers = three-body
 * (A0 B0 C0 Ainf Binf Cinf), a species token + branch index = photolysis, nothing =
 * condensation (counted, not stored). The blocks must appear in that order. The reaction
 * position is the 0-based place in the two-body, three-body, photolysis sequence. */
void Read_Network(
        const char *path,
        char    react_names[NREACT][MLRCTNM],
        double  *A0_2B,
        double  *B0_2B,
        double  *C0_2B,
        double  *A0_3B,
        double  *B0_3B,
        double  *C0_3B,
        double  *Ainf_3B,
        double  *Binf_3B,
        double  *Cinf_3B,
        int     *branch_ind
){
    FILE    *fp_rct;    /* File containing reaction descriptions */

    fp_rct = fopen(path, "r");
    if ( fp_rct == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    {
        char line[1024], tok[64];
        int  lineno = 0, n2b = 0, n3b = 0, ncld = 0, nph = 0;
        int  klass, klass_prev = 0, pos, nf, ntok;
        double vals[6];
        while ( fgets(line, sizeof(line), fp_rct) != NULL ) {
            lineno++;
            char *s = line;
            while ( *s==' ' || *s=='\t' ) ++s;
            if ( *s=='\0' || *s=='\n' || *s=='\r' || *s=='#' ) continue;
            char *lb = strchr(s, '[');
            char *rb = (lb != NULL) ? strchr(lb, ']') : NULL;
            if ( lb == NULL || rb == NULL ) {
                printf("\nFATAL: %s line %d: expected '<id> [ formula ] ...'\n", path, lineno);
                exit(EXIT_FAILURE);
            }
            /* Formula: trimmed text between the brackets. */
            char *f0 = lb+1;
            while ( *f0==' ' || *f0=='\t' ) ++f0;
            char *f1 = rb;
            while ( f1 > f0 && (f1[-1]==' ' || f1[-1]=='\t') ) --f1;
            int flen = (int)(f1 - f0);
            if ( flen <= 0 ) {
                printf("\nFATAL: %s line %d: empty formula\n", path, lineno);
                exit(EXIT_FAILURE);
            }
            if ( flen >= MLRCTNM ) {
                printf("\nFATAL: %s line %d: formula longer than MLRCTNM-1=%d characters\n", path, lineno, MLRCTNM-1);
                exit(EXIT_FAILURE);
            }
            /* Leading numbers after ']' decide the class. */
            char *p = rb+1;
            nf = 0;
            while ( nf < 6 ) {
                char *endp;
                double v = strtod(p, &endp);
                if ( endp == p ) break;
                vals[nf++] = v;
                p = endp;
            }
            ntok = ( sscanf(p, "%63s", tok) == 1 );
            if      ( nf == 3 )          klass = 1;  /* two-body */
            else if ( nf == 6 )          klass = 2;  /* three-body */
            else if ( nf == 0 && !ntok ) klass = 3;  /* condensation */
            else if ( nf == 0 &&  ntok ) klass = 4;  /* photolysis */
            else {
                printf("\nFATAL: %s line %d: unexpected column structure (%d numbers after ']')\n", path, lineno, nf);
                exit(EXIT_FAILURE);
            }
            if ( klass < klass_prev ) {
                printf("\nFATAL: %s line %d: reaction blocks out of order (expected two-body, three-body, condensation, photolysis)\n", path, lineno);
                exit(EXIT_FAILURE);
            }
            klass_prev = klass;
            pos = -1;
            switch ( klass ) {
                case 1:
                    if ( n2b >= NTWOBODY ) { printf("\nFATAL: %s: more than NTWOBODY=%d two-body reactions (line %d); run `make generate`\n", path, NTWOBODY, lineno); exit(EXIT_FAILURE); }
                    pos = n2b;
                    A0_2B[n2b] = vals[0]; B0_2B[n2b] = vals[1]; C0_2B[n2b] = vals[2];
                    n2b++;
                    break;
                case 2:
                    if ( n3b >= NTHREEBODY ) { printf("\nFATAL: %s: more than NTHREEBODY=%d three-body reactions (line %d); run `make generate`\n", path, NTHREEBODY, lineno); exit(EXIT_FAILURE); }
                    pos = NTWOBODY + n3b;
                    A0_3B[n3b]   = vals[0]; B0_3B[n3b]   = vals[1]; C0_3B[n3b]   = vals[2];
                    Ainf_3B[n3b] = vals[3]; Binf_3B[n3b] = vals[4]; Cinf_3B[n3b] = vals[5];
                    n3b++;
                    break;
                case 3:
                    ncld++;
                    break;
                case 4:
                    if ( nph >= NPHOTO ) { printf("\nFATAL: %s: more than NPHOTO=%d photolysis reactions (line %d); run `make generate`\n", path, NPHOTO, lineno); exit(EXIT_FAILURE); }
                    pos = NTWOBODY + NTHREEBODY + nph;
                    if ( sscanf(p, "%63s %d", tok, &branch_ind[nph]) != 2 ) {
                        printf("\nFATAL: %s line %d: photolysis line needs '<species> <branch index>' after ']'\n", path, lineno);
                        exit(EXIT_FAILURE);
                    }
                    nph++;
                    break;
            }
            if ( pos >= 0 ) {
                memcpy(react_names[pos], f0, flen);
                react_names[pos][flen] = '\0';
            }
        }
        fclose(fp_rct);
        if ( n2b != NTWOBODY || n3b != NTHREEBODY || ncld != NCLDRCT || nph != NPHOTO ) {
            printf("\nFATAL: Nominal-network.txt has %d two-body, %d three-body, %d condensation and %d photolysis reactions, "
                   "but Parameters.h has NTWOBODY=%d, NTHREEBODY=%d, NCLDRCT=%d, NPHOTO=%d; run `make generate`\n",
                   n2b, n3b, ncld, nph, NTWOBODY, NTHREEBODY, NCLDRCT, NPHOTO);
            exit(EXIT_FAILURE);
        }
        printf("\nReactions: %d two-body, %d three-body, %d photolysis (%d condensation lines skipped)\n",
               n2b, n3b, nph, ncld);
    }
}

//==============================================================================================
// The atmosphere: the altitude grid and the profiles on it (pressure, temperature, Kzz).
//==============================================================================================
void Read_Atmosphere(
        const char *altitude_file,
        const char *profile_file,
        double  *altitude,
        double  *alt_interf,
        double  *temperature,
        double  *pressure,
        double  *Kzz
){
    FILE    *fp_atm;    /* Files containing atmospheric properties, e.g. temperature */
    int i;
    char tok[64];

    printf("\nAtmospheric profiles:\n\t");

    /* The altitude grid is a BUILD input (docs/adr/0008): the generator derives NLEVEL from the
     * number of values in this file, so the file must hold exactly NLEVEL increasing values,
     * separated by blanks or line ends; a '#' starts a comment (since 2026-11-18, here and in the
     * generator). */
    fp_atm = fopen(altitude_file, "r");
    if ( fp_atm == NULL ) { printf("\nFATAL: cannot open %s\n", altitude_file); exit(EXIT_FAILURE); }
    for( i=0;i<NLEVEL;++i ){
        /* Data read has unit of cm */
        if ( !Text_Next_Token(fp_atm, tok, sizeof(tok), NULL, altitude_file) || !Text_Number(tok, &altitude[i]) ) {
            printf("\nFATAL: %s holds fewer than NLEVEL=%d altitudes (or a non-number at value %d); the altitude "
                   "grid is a build input: run `make CONFIG=<this configuration>`\n", altitude_file, NLEVEL, i+1);
            exit(EXIT_FAILURE);
        }
        if ( i != 0 && !(altitude[i] > altitude[i-1]) ) {
            printf("\nFATAL: %s: altitudes must increase (value %d = %g after %g)\n",
                   altitude_file, i+1, altitude[i], altitude[i-1]);
            exit(EXIT_FAILURE);
        }
        if( i != 0 ) { alt_interf[i] = 0.5*(altitude[i]+altitude[i-1]); }
    }
    if ( Text_Next_Token(fp_atm, tok, sizeof(tok), NULL, altitude_file) ) {
        printf("\nFATAL: %s holds more than NLEVEL=%d altitudes; the altitude grid is a build input: "
               "run `make CONFIG=<this configuration>`\n", altitude_file, NLEVEL);
        exit(EXIT_FAILURE);
    }
    alt_interf[0] = altitude[0] - (alt_interf[1]-altitude[0]); // Bottom interface
    alt_interf[NINTERF-1] = altitude[NINTERF-2] + (altitude[NINTERF-2]-alt_interf[NINTERF-2]); // Top interface
    fclose(fp_atm);

    double Kzz_tmp[NLEVEL]; // Temporary variables to store Kzz at level center (not interface)
    /* Two header lines, whatever they hold, then one row per level: data column 1, 2, and 3 are
     * pressure, temperature, and Kzz, repectively ('#' comments and blank lines ignored among
     * the rows). */
    {
        double rows[NLEVEL*3];
        int n = Read_Numeric_Rows_After( profile_file, 2, 3, NLEVEL, rows,
                    "pressure, temperature, Kzz, one row per level of the altitude grid, after two header lines" );
        if ( n != NLEVEL ) {
            printf("\nFATAL: %s holds fewer than NLEVEL=%d rows of pressure, temperature, Kzz (row %d); "
                   "the profile must be on the altitude grid of %s\n", profile_file, NLEVEL, n+1, altitude_file);
            exit(EXIT_FAILURE);
        }
        for( i=0;i<NLEVEL;++i ){
            pressure[i]     = rows[3*i];
            temperature[i]  = rows[3*i+1];
            Kzz_tmp[i]      = rows[3*i+2];
            // Unit conversion
            pressure[i] *= 1.0e-1; // Convert from dyne/cm2 to Pa
        }
    }
    // Interpolate to interface
    LinSplInterp_FillValue(
        NLEVEL, altitude, Kzz_tmp,
        NINTERF, alt_interf, Kzz,
        Kzz_tmp[0], Kzz_tmp[NLEVEL-1]   // Set value as boundary value if not in the "altitude" range
    );

    printf("\nAltitude at interface (cm), Kzz (cm2/s), Altitude at level center (cm),");
    printf(" Pressure (Pa), Temperature (K)");
    for( i=0;i<NLEVEL;++i ){
        printf("\n%13.6e %13.6e %13.6e %13.6e %13.6e",
                alt_interf[i], Kzz[i],
                altitude[i], pressure[i], temperature[i]);
    }
    printf("\n%13.6e %13.6e", alt_interf[NINTERF-1], Kzz[NINTERF-1]);
}

//==============================================================================================
// A state: the number densities of every species on the levels, and the elapsed time.
//==============================================================================================
/* A state file is a CSV in the model's own output layout (WriteOutput_csv of utils.c): a label
 * line, the elapsed time, a header row "Altitude,<species>,...", then one row per level of the
 * altitude and the number densities (cm-3). Columns are matched by name, so any output of a
 * previous run on the same species list is a valid initial state. The header must name every
 * species once; every cell of the NLEVEL rows must be a number; a file with fewer or more rows
 * than NLEVEL is refused (until 2026-11-18 a short file was read with its last row repeated).
 * reset_time_elapsed: 1 = the time handed back is zero whatever the file holds ([run]
 * reset_time_elapsed of the run configuration). */
void Read_State(
        const char *path,
        int     reset_time_elapsed,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        double  *conc_var,  /* 2D array */
        double  *conc_fix,  /* 2D array */
        double  *time
){
    FILE    *fp_ini;    /* File containing initial conditions for species */
    const size_t nbuf = (size_t)(NSPEC+2)*64 + 1024;    /* a row has NSPEC+1 cells of 14 characters */
    char    *buffer = (char*)malloc(nbuf);
    char    *pstr_tmp, *s;
    int     iq_order[NSPEC]; /* Species' order in initial condition file */
    int     iq_tmp, lineno = 0;
    int     i, j;
    double  v;

    printf("\nInitial conditions:");

    if ( buffer == NULL ) { printf("\nFATAL: out of memory reading %s\n", path); exit(EXIT_FAILURE); }
    fp_ini = fopen(path, "r");
    if ( fp_ini == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    // The label line, whatever it holds
    if ( Text_Get_Line(fp_ini, buffer, nbuf, &lineno, path) == NULL ) {
        printf("\nFATAL: %s is empty\n", path);
        exit(EXIT_FAILURE);
    }
    // Read integrated time
    s = Text_Next_Line(fp_ini, buffer, nbuf, &lineno, path);
    if ( s == NULL || !Text_Number(s, time) ) {
        printf("\nFATAL: %s line %d: expected the elapsed time, one number, on the line after the label\n", path, lineno);
        exit(EXIT_FAILURE);
    }
    printf("\nElapsed time read from the initial state: %15.8e s", *time);
    if ( reset_time_elapsed ) {
        printf("\n[run] reset_time_elapsed = 1: starting at t = 0");
        *time = 0.0;
    } else {
        printf("\n[run] reset_time_elapsed = 0: resuming from t = %15.8e s", *time);
    }
    // Get species' order
    s = Text_Next_Line(fp_ini, buffer, nbuf, &lineno, path);
    if ( s == NULL ) {
        printf("\nFATAL: %s: no header row of species names after the elapsed time\n", path);
        exit(EXIT_FAILURE);
    }
    pstr_tmp = strtok(s, ","); // Altitude
    printf("\nSpecies index from the initial state:");
    {
        /* The header must name every species of the species list exactly once (2026-11-05: a state
         * written for another species list, e.g. before the fixed species Unknown_UV existed, is
         * refused with the names it lacks instead of being read wrong). */
        int seen[NSPEC], nbad = 0;
        for( i=0;i<NSPEC;++i ){ seen[i] = 0; }
        for( i=0;i<NSPEC;++i ){
            pstr_tmp = strtok(NULL, ",\r\n");
            if( pstr_tmp == NULL ){ break; }
            iq_order[i] = GetSpcIndex(spc_var_names, spc_fix_names, pstr_tmp);
            if( iq_order[i] == -9999 ){
                printf("\nFATAL: %s: species '%s' is not in the species list\n", path, pstr_tmp);
                exit(EXIT_FAILURE);
            }
            seen[iq_order[i]] += 1;
            printf(" %d", iq_order[i]);
        }
        if( i == NSPEC && strtok(NULL, ",\r\n") != NULL ){ nbad = 1; }
        for( j=0;j<NSPEC;++j ){ if( seen[j] != 1 ){ nbad = 1; } }
        if( nbad ){
            printf("\nFATAL: %s: the header must name each of the %d species of the species list once (%d columns read);",
                   path, NSPEC, i);
            for( j=0;j<NSPEC;++j ){
                if( seen[j] != 1 ){
                    printf(" %s %s", ( j < NVAR ) ? spc_var_names[j] : spc_fix_names[j-NVAR], seen[j] ? "repeated;" : "missing;");
                }
            }
            printf(" a state written for another species list needs the missing columns added\n");
            exit(EXIT_FAILURE);
        }
    }
    // Get species' concentrations
    for( i=0;i<NLEVEL;++i ){
        s = Text_Next_Line(fp_ini, buffer, nbuf, &lineno, path);
        if ( s == NULL ) {
            printf("\nFATAL: %s holds %d rows of number densities, fewer than NLEVEL=%d; a state must be on the "
                   "model's altitude grid\n", path, i, NLEVEL);
            exit(EXIT_FAILURE);
        }
        pstr_tmp = strtok(s, ",\r\n"); /* Height (cm) */
        if ( pstr_tmp == NULL || !Text_Number(pstr_tmp, &v) ) {
            printf("\nFATAL: %s line %d: the altitude of the row of level %d is not a number\n", path, lineno, i);
            exit(EXIT_FAILURE);
        }
        for( j=0;j<NSPEC;++j ){
            pstr_tmp = strtok(NULL, ",\r\n");   /* Get value */
            if( pstr_tmp == NULL ){
                printf("\nFATAL: %s line %d: the row of level %d has fewer than %d values\n", path, lineno, i, NSPEC);
                exit(EXIT_FAILURE);
            }
            if ( !Text_Number(pstr_tmp, &v) ) {
                printf("\nFATAL: %s line %d: '%s' in the row of level %d is not a number\n", path, lineno, pstr_tmp, i);
                exit(EXIT_FAILURE);
            }
            iq_tmp = iq_order[j];   /* Get index */
            if( iq_tmp < NVAR ){ // Variable species
                conc_var[i*NVAR+iq_tmp] = v;
            } else { // Fixed species
                iq_tmp -= NVAR;
                conc_fix[i*NFIX+iq_tmp] = v;
            }
        }
        if ( strtok(NULL, ",\r\n") != NULL ) {
            printf("\nFATAL: %s line %d: the row of level %d has more than %d values\n", path, lineno, i, NSPEC);
            exit(EXIT_FAILURE);
        }
    }
    if ( Text_Next_Line(fp_ini, buffer, nbuf, &lineno, path) != NULL ) {
        printf("\nFATAL: %s line %d: more than NLEVEL=%d rows of number densities; a state must be on the "
               "model's altitude grid\n", path, lineno, NLEVEL);
        exit(EXIT_FAILURE);
    }
    fclose(fp_ini);
    free(buffer);

    printf("\nNumber density of fixed species %s (index=%d) is:\n",
            spc_fix_names[INDSPCM], INDSPCM);
    for( i=0;i<NLEVEL;++i ){
        printf("%13.6e ", conc_fix[i*NFIX+INDSPCM]); }

    /* TBD: Print out initial conditions */
}

//==============================================================================================
// The boundary files: fluxes at the top and at the bottom, fixed mixing ratios at the bottom.
//==============================================================================================
/* The rows "<species> <value>" of one boundary file, in file order, into index[] (the variable
 * species) and value[] (both NVAR long); returns their number. Blank lines and '#' comments are
 * ignored and a '#' comment may follow the value. Until 2026-11-18 the first line was skipped
 * whatever it held and no other comment was known, a species the list lacks was skipped with a
 * message, a fixed species silently, and a row without a value crashed. Now every row must name
 * a variable species of the species list, once, and give it one number: anything else stops the
 * run, because a row that is silently not applied is a boundary condition other than the one
 * the file states. */
static int read_species_values(
        const char *path,
        const char *what,       /* what the value is, for the messages */
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        int     *index,
        double  *value
){
    FILE   *fp = fopen(path, "r");
    char    line[2048], name[MLSPCNM], *s, *p, *hash;
    int     lineno = 0, n = 0, i, isp;
    size_t  len;

    if ( fp == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    while ( (s = Text_Next_Line(fp, line, sizeof(line), &lineno, path)) != NULL ) {
        len = strcspn(s, " \t\r\n");
        if ( len >= MLSPCNM ) {
            printf("\nFATAL: %s line %d: '%.*s' is not a species of the species list (a row is a species and %s)\n",
                   path, lineno, (int)len, s, what);
            exit(EXIT_FAILURE);
        }
        memcpy(name, s, len);
        name[len] = '\0';
        isp = -1;
        for ( i=0;i<NVAR;++i ) { if ( strcmp(spc_var_names[i], name) == 0 ) { isp = i; break; } }
        if ( isp < 0 ) {
            for ( i=0;i<NFIX;++i ) {
                if ( strcmp(spc_fix_names[i], name) == 0 ) {
                    printf("\nFATAL: %s line %d: '%s' is a fixed species; only a variable species can be given %s\n",
                           path, lineno, name, what);
                    exit(EXIT_FAILURE);
                }
            }
            printf("\nFATAL: %s line %d: '%s' is not a species of the species list (a row is a species and %s)\n",
                   path, lineno, name, what);
            exit(EXIT_FAILURE);
        }
        for ( i=0;i<n;++i ) {
            if ( index[i] == isp ) {
                printf("\nFATAL: %s line %d: '%s' is listed twice\n", path, lineno, name);
                exit(EXIT_FAILURE);
            }
        }
        /* the value: one number, then nothing but a '#' comment */
        p = s + len;
        hash = strchr(p, '#');
        if ( hash != NULL ) *hash = '\0';
        if ( !Text_Number(p, &value[n]) ) {
            printf("\nFATAL: %s line %d: '%s' must be followed by one number, %s\n", path, lineno, name, what);
            exit(EXIT_FAILURE);
        }
        index[n++] = isp;
    }
    fclose(fp);
    return n;
}

/* Top and bottom fluxes (cm-2 s-1, positive upward; zero for a species no file names) and the
 * species pinned at the bottom: ind_fix_bottom gets their indices (their number is the build
 * input NFIXBOTTOM) and conc_var their number density at level 0, the file's mixing ratio times
 * M there (conc_fix must hold the state's M already). */
void Read_Boundary(
        const char *top_flux_file,
        const char *bottom_flux_file,
        const char *bottom_vmr_file,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        const double *conc_fix,
        double  *conc_var,
        double  *Phi_top,
        double  *Phi_bottom,
        int     *ind_fix_bottom
){
    int     i, n;
    int     index[NVAR];
    double  value[NVAR];

    printf("\nReading boundary conditions:");

    // If not specified through the file, by default, fluxes of variable species are zeros.
    for( i=0;i<NVAR;++i ){
        Phi_top[i]      = 0.0;
        Phi_bottom[i]   = 0.0;
    }

    // Read specified fluxes from the file. Note the unit must match (currently the unit should be
    // cm-2 s-1).
    /* --------------------------Top boundary fluxes----------------------------------------------*/
    n = read_species_values( top_flux_file, "its flux at the top boundary, cm-2 s-1",
                             spc_var_names, spc_fix_names, index, value );
    for( i=0;i<n;++i ){
        Phi_top[index[i]]    = value[i];
        printf("\n\t%s (index=%d) has top boundary flux of %13.6e", spc_var_names[index[i]], index[i],
                Phi_top[index[i]]);
    }
    /* --------------------------Bottom boundary fluxes-------------------------------------------*/
    n = read_species_values( bottom_flux_file, "its flux at the bottom boundary, cm-2 s-1",
                             spc_var_names, spc_fix_names, index, value );
    for( i=0;i<n;++i ){
        Phi_bottom[index[i]]    = value[i];
        printf("\n\t%s (index=%d) has bottom boundary flux of %13.6e", spc_var_names[index[i]], index[i],
                Phi_bottom[index[i]]);
    }
    /* -------------------------Bottom boundary condition file------------------------------------*/
    n = read_species_values( bottom_vmr_file, "its fixed mixing ratio at the bottom boundary",
                             spc_var_names, spc_fix_names, index, value );
    if( n != NFIXBOTTOM ){
        printf("\nFATAL: %s lists %d variable species but Parameters.h has NFIXBOTTOM=%d; run `make generate`\n", bottom_vmr_file, n, NFIXBOTTOM);
        exit(EXIT_FAILURE);
    }
    for( i=0;i<n;++i ){
        ind_fix_bottom[i]           = index[i];
        conc_var[0*NVAR+index[i]]   = value[i] * conc_fix[0*NFIX+INDSPCM]; // 0 suggests we are dealing with the bottom layer
        printf("\n\t%s (index=%d) has boundary mixing ratio of %13.6e", spc_var_names[index[i]],
                ind_fix_bottom[i], value[i]);
    }
}


/* The readers of the radiation scheme (the stellar flux, the absorber list, the cross sections and
 * their temperature sets: Initialize_Photo and Read_Temperature_Sets of this file until 2026-11-17)
 * are Read_Radiation of src/radiation.c. */


// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// Read_Special_Reactions - read the special reactions file ([network] special_reactions in config.ini)
//      Rate-law post-processing applied after the generic two-/three-body Arrhenius pass
//      (Update_RCOEF_Special). Format: '|'-delimited columns
//          form | target | third_body | ref | a | b [| c | d]
//      (c and d are optional, used by TROE; a six-column row is the OASIS format).
//      Reactions and species are referenced by name (whitespace and [ ] ignored). Rows are
//      stored, and later applied, in file order. Any problem is fatal: a silently skipped row
//      would change the chemistry.
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
void Read_Special_Reactions(
        const char *path,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        char    react_names[NREACT][MLRCTNM],
        SpecialReactions *sp
){
    const char *fname = path;
    FILE *fp_sp = fopen(fname, "r");
    if ( fp_sp == NULL ) {
        printf("\nFATAL: cannot open %s\n", fname);
        exit(EXIT_FAILURE);
    }
    char sp_line[512];
    int  lineno = 0;
    sp->n = 0;
    printf("\nSpecial reactions (%s):\n", fname);
    while ( fgets(sp_line, sizeof(sp_line), fp_sp) != NULL ) {
        lineno++;
        /* Skip blank lines and comments (first non-space char is '#'). */
        char *p = sp_line;
        while ( *p==' ' || *p=='\t' ) ++p;
        if ( *p=='\0' || *p=='\n' || *p=='\r' || *p=='#' ) continue;

        /* Split into up to 8 '|'-delimited fields, PRESERVING empty cells
         * (strtok would collapse them and misalign the columns). Fields 7 and 8 (c, d) are
         * optional: a six-column row is the OASIS format. */
        char *fields[8] = {(char*)"",(char*)"",(char*)"",(char*)"",(char*)"",(char*)"",(char*)"",(char*)""};
        int nf = 0;
        fields[nf++] = sp_line;
        for ( char *q=sp_line; *q && nf<8; ++q ) {
            if ( *q=='|' ) { *q='\0'; fields[nf++] = q+1; }
        }
        if ( nf < 2 ) {
            printf("\nFATAL: %s line %d: expected '|'-delimited columns (form | target | ...)\n",
                    fname, lineno);
            exit(EXIT_FAILURE);
        }
        /* Trim leading/trailing whitespace of each field in place. */
        for ( int f=0; f<8; ++f ) {
            char *s = fields[f];
            while ( *s==' '||*s=='\t'||*s=='\n'||*s=='\r' ) ++s;
            fields[f] = s;
            int len = (int)strlen(s);
            while ( len>0 && (s[len-1]==' '||s[len-1]=='\t'||s[len-1]=='\n'||s[len-1]=='\r') ) s[--len]='\0';
        }
        char *form_s = fields[0];
        char *target = fields[1];
        char *tb_s   = fields[2];
        char *ref_s  = fields[3];
        char *a_s    = fields[4];
        char *b_s    = fields[5];
        char *c_s    = fields[6];
        char *d_s    = fields[7];

        if ( sp->n >= NSPECIAL_MAX ) {
            printf("\nFATAL: %s: more than NSPECIAL_MAX=%d reactions (line %d); raise NSPECIAL_MAX in Parameters.h\n",
                    fname, NSPECIAL_MAX, lineno);
            exit(EXIT_FAILURE);
        }

        /* Form. */
        int form;
        if      ( strcmp(form_s,"LINDEMANN")==0 )  form = FORM_LINDEMANN;
        else if ( strcmp(form_s,"REVERSE_EQ")==0 ) form = FORM_REVERSE_EQ;
        else if ( strcmp(form_s,"CUSTOM_CL2")==0 ) form = FORM_CUSTOM_CL2;
        else if ( strcmp(form_s,"PRESCALE_M")==0 ) form = FORM_PRESCALE_M;
        else if ( strcmp(form_s,"TROE")==0 )       form = FORM_TROE;
        else if ( strcmp(form_s,"CO_OH_JW06")==0 ) form = FORM_CO_OH_JW06;
        else if ( strcmp(form_s,"HET_NUCLEATION")==0 ) form = FORM_HET_NUCLEATION;
        else { printf("\nFATAL: %s line %d: unknown form '%s'\n", fname, lineno, form_s); exit(EXIT_FAILURE); }

        /* Target reaction (required for every form). */
        int tpos = FindReactIndex(react_names, target);
        if ( tpos == -1 ) { printf("\nFATAL: %s line %d: target reaction not found: '%s'\n", fname, lineno, target); exit(EXIT_FAILURE); }
        if ( tpos == -2 ) { printf("\nFATAL: %s line %d: target reaction ambiguous: '%s'\n", fname, lineno, target); exit(EXIT_FAILURE); }

        int ref = -1, tb = -1;
        double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
        if ( tb_s[0] != '\0' ) {
            tb = GetSpcIndex(spc_var_names, spc_fix_names, tb_s); /* M -> NVAR+INDSPCM */
            if ( tb < 0 ) { printf("\nFATAL: %s line %d: third_body species not found: '%s'\n", fname, lineno, tb_s); exit(EXIT_FAILURE); }
        }
        if ( ref_s[0] != '\0' ) {
            ref = FindReactIndex(react_names, ref_s);
            if ( ref == -1 ) { printf("\nFATAL: %s line %d: ref reaction not found: '%s'\n", fname, lineno, ref_s); exit(EXIT_FAILURE); }
            if ( ref == -2 ) { printf("\nFATAL: %s line %d: ref reaction ambiguous: '%s'\n", fname, lineno, ref_s); exit(EXIT_FAILURE); }
        }
        if ( a_s[0] != '\0' ) a = atof(a_s);
        if ( b_s[0] != '\0' ) b = atof(b_s);
        if ( c_s[0] != '\0' ) c = atof(c_s);
        if ( d_s[0] != '\0' ) d = atof(d_s);

        /* Per-form required-parameter checks. */
        if ( form==FORM_LINDEMANN && tb<0 ) { printf("\nFATAL: %s line %d: LINDEMANN requires third_body\n", fname, lineno); exit(EXIT_FAILURE); }
        if ( form==FORM_LINDEMANN && (tpos < NTWOBODY || tpos >= NTWOBODY+NTHREEBODY) ) {
            printf("\nFATAL: %s line %d: LINDEMANN target must be a three-body reaction (it needs kinf): '%s'\n", fname, lineno, target);
            exit(EXIT_FAILURE);
        }
        if ( (form==FORM_REVERSE_EQ||form==FORM_CUSTOM_CL2) && ref<0 ) { printf("\nFATAL: %s line %d: %s requires ref\n", fname, lineno, form_s); exit(EXIT_FAILURE); }
        if ( form==FORM_TROE && tb<0 ) { printf("\nFATAL: %s line %d: TROE requires third_body\n", fname, lineno); exit(EXIT_FAILURE); }
        if ( form==FORM_TROE && (tpos < NTWOBODY || tpos >= NTWOBODY+NTHREEBODY) ) {
            printf("\nFATAL: %s line %d: TROE target must be a three-body reaction (it needs kinf): '%s'\n", fname, lineno, target);
            exit(EXIT_FAILURE);
        }
        if ( form==FORM_TROE && !( a >= 0.0 && c >= 0.0 && (a > 0.0 || c > 0.0) && b >= 0.0 && d >= 0.0 ) ) {
            printf("\nFATAL: %s line %d: TROE needs Fc = a*exp(-T/b) + c*exp(-T/d) > 0: a, c >= 0 with one of them > 0, "
                   "b, d >= 0 (empty or 0: that term is constant)\n", fname, lineno);
            exit(EXIT_FAILURE);
        }
        if ( form==FORM_CO_OH_JW06 && tb<0 ) { printf("\nFATAL: %s line %d: CO_OH_JW06 requires third_body\n", fname, lineno); exit(EXIT_FAILURE); }
        if ( form==FORM_CO_OH_JW06 && !(a > 0.0) ) {
            printf("\nFATAL: %s line %d: CO_OH_JW06 requires a > 0 (third-body efficiency relative to He)\n", fname, lineno);
            exit(EXIT_FAILURE);
        }
        if ( form==FORM_HET_NUCLEATION && tb<0 ) { printf("\nFATAL: %s line %d: HET_NUCLEATION requires third_body (the background gas of the diffusivity)\n", fname, lineno); exit(EXIT_FAILURE); }
        if ( form==FORM_HET_NUCLEATION && tpos >= NTWOBODY ) {
            printf("\nFATAL: %s line %d: HET_NUCLEATION target must be a two-body reaction 'vapour + particle -> particle': '%s'\n", fname, lineno, target);
            exit(EXIT_FAILURE);
        }
        if ( form==FORM_HET_NUCLEATION && !( a > 0.0 && b > 0.0 && b <= 1.0 && c > 0.0 && d > 0.0 ) ) {
            printf("\nFATAL: %s line %d: HET_NUCLEATION needs a = particle radius (cm) > 0, b = accommodation coefficient in (0, 1], "
                   "c = vapour molecular mass (amu) > 0, d = third-body molecular mass (amu) > 0\n", fname, lineno);
            exit(EXIT_FAILURE);
        }
        if ( form!=FORM_TROE && form!=FORM_HET_NUCLEATION && (c_s[0] != '\0' || d_s[0] != '\0') ) {
            printf("\nFATAL: %s line %d: columns c and d are only used by TROE and HET_NUCLEATION\n", fname, lineno);
            exit(EXIT_FAILURE);
        }

        sp->form  [sp->n] = form;
        sp->target[sp->n] = tpos;
        sp->ref   [sp->n] = ref;
        sp->tb    [sp->n] = tb;
        sp->a     [sp->n] = a;
        sp->b     [sp->n] = b;
        sp->c     [sp->n] = c;
        sp->d     [sp->n] = d;
        printf("\t[%2d] %-10s target=%-4d ref=%-4d tb=%-4d a=%-10g b=%-10g c=%-10g d=%-10g  %s\n",
               sp->n, form_s, tpos, ref, tb, a, b, c, d, target);
        sp->n++;
    }
    fclose(fp_sp);
    printf("Loaded %d special reactions from %s.\n", sp->n, fname);
}
