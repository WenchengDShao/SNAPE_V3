/*
 *
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/config.h"

/**
 * Allocate a matrix of size n x n
 */
double** allocate_matrix(int nrow, int ncol) {
    double **matrix = (double**)malloc(nrow * sizeof(double*));
    for (int i = 0; i < nrow; i++) {
        matrix[i] = (double*)malloc(ncol * sizeof(double));
    }
    printf("Allocating matrix[%d][%d]\n", ncol, nrow);
    return matrix;
}
int** allocate_matrix_int(int nrow, int ncol) {
    int **matrix = (int**)malloc(nrow * sizeof(int*));
    for (int i = 0; i < nrow; i++) {
        matrix[i] = (int*)malloc(ncol * sizeof(int));
    }
    return matrix;
}

/**
 * Free a matrix of size n x n
 */
void free_matrix(double **matrix, int nrow, int ncol) {
    for (int i = 0; i < nrow; i++) {
        free(matrix[i]);
    }
    free(matrix);
}
void free_matrix_int(int **matrix, int nrow, int ncol) {
    for (int i = 0; i < nrow; i++) {
        free(matrix[i]);
    }
    free(matrix);
}

/*******
Adapted from https://www.bragitoff.com/2018/02/linear-spline-piecewise-interpolation-c-program/.
Function to perform piecewise linear spline interpolation
Parameters:
n: no. of data-points
x[n]: x-axis points, must increase as index increases
y[n]: y-axis points
N: size of the array storing the interpolated x and y points
X[n]: array that stores the interpolated x-axis points, must increase as index increases
Y[n]: array that stores the interpolated y-axis points
FillValue1: points left to x[0] will be set as this value.
FillValue2: points right to x[n-1] will be set as this value.
********/
void LinSplInterp_FillValue(
        int n, double *x, double *y, int N, double *X, double *Y, 
        double FillValue1, double FillValue2
){
    int i, j;
    double xn, yn;

    /* First, set Y[] as FillValue1 if X[] < x[0]. */
    j = 0;
    xn = X[j];
    while ( xn < x[0] ){
        Y[j] = FillValue1;
        ++j;
        if ( j == N ) {
            break;
        } else {
            xn = X[j];
        }
    }
    /* Second, interpolate if x[0] <= X[] <= x[n-1]. */
    for ( i=0;i<n-1;++i ){
        while ( xn <= x[i+1] ){
            yn = (y[i+1]-y[i])*(xn-x[i])/(double)(x[i+1]-x[i])+y[i];
            Y[j] = yn;
            ++j;
            if ( j == N ) {
                break;
            } else {
                xn = X[j];
            }
        }
        if(j == N) {
            break;
        }
    }

    /* Third, set Y[] as FillValue2 if X[] > x[n-1]. */
    if ( j < N ) {
        for ( i=j;i<N;++i ) {
            Y[i] = FillValue2;
        }
    }

}

//==================================================================================================
// Get species index from its name. Fixed species indexes start from NVAR.
//==================================================================================================

int GetSpcIndex(
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        char    *spnm
){
    int i;
    for ( i=0;i<NFIX;++i ) {
        if ( strcmp(spc_fix_names[i], spnm) == 0 ) {
            return (NVAR+i);
        }
    }
    for ( i=0;i<NVAR;++i ) {
        if ( strcmp(spc_var_names[i], spnm) == 0 ) {
            return (i);
        }
    }
    printf("\nERROR: cannot find the species %s!\n", spnm);
    return (-9999); /* Cannot find the species */
}

// ========================================================================
// Set negative concentrations in y to zero. Every negative value is clamped;
// a message (one line per call, on stderr) is printed only when at least one
// of them is larger in magnitude than the integrator's absolute tolerance for
// that entry (abs_tol, NLEVEL*NVAR), because smaller ones are round-off: a
// species decaying to zero (e.g. a liquid-phase species below the cloud under
// Scheme 0) produces them at every step, and reporting each one flooded the
// log with millions of lines. *n is set to -1 (kept for the callers).
// ========================================================================
//
void Check_Negative(double *y, const double *abs_tol, int *n)
{
    int i, j;
    *n = -1;
    int cnt = 0, cnt_big = 0;   // negatives clamped; of them, below -abs_tol
    int i_min = -1, j_min = -1;
    double y_min = 0.0;
    for (i=0;i<NLEVEL;++i) {
        for (j=0;j<NVAR;++j) {
            double v = y[i*NVAR+j];
            if (v < 0.0) {
                if (-v > abs_tol[i*NVAR+j]) ++cnt_big;
                if (v < y_min) { y_min = v; i_min = i; j_min = j; }
                y[i*NVAR+j] = 0.0;
                ++cnt;
            }
        }
    }
    if (cnt_big > 0) {
        fprintf(stderr,
                "Check_Negative: %d negative concentrations set to zero, %d of them below -abs_tol; "
                "most negative %13.6e at level %d, species %d\n", cnt, cnt_big, y_min, i_min, j_min);
    }
}
void Check_Negative_Damp(double *y, double *y_next, int *n)
{
    int i, j;
    *n = -1;
    int cnt = 0; // count for negative values
    for (i=0;i<NLEVEL;++i) {
        for (j=0;j<NVAR;++j) {
            if (y_next[i*NVAR+j] < 0.0) {
                //fprintf(stderr, 
                //        "Error: %d th layer and %d th species has negative concentration: %13.6e. ",
                //        i, j, y[i*NVAR+j]);
                y_next[i*NVAR+j] = fmax(1.0E-30,0.5*y[i*NVAR+j]); // y must be positive
                ++cnt;
                //fprintf(stderr, "Please retry with smaller time step\n");
                //*n = i*NVAR+j;
                //abort();
            }
        }
    }
    fprintf(stderr, " %d ", cnt);
}

// ========================================================================
// Check whether the simulation has reached steady state.
// Criterion (it must hold for every non-negligible species at every level):
//   relative change rate |Δ[X]| / (max(|c_old|,|c_new|)*dt) < SS_RATE_MAX (1e-9 s-1)
// Species ignored when: number density < SS_CONC_MIN (1 cm-3), or mixing ratio <
// SS_MIXRAT_MIN (1e-12). Only active after tstart >= SS_TSTART (1e4 s). The thresholds are in
// Parameters.h. (Until 2026-11-18 this comment named two criteria, 0.01 and 1e-4 s-1, that the
// code had not applied for a long time.)
// Returns 1 if steady state reached, 0 otherwise.
// ========================================================================
int CheckSteadyState(
    double *conc_old,  /* conc_var snapshot before the step */
    double *conc_new,  /* conc_var after the step */
    double *conc_fix,  /* fixed species concentrations [NLEVEL*NFIX] */
    double  dt,        /* time interval of the step, seconds */
    double  tstart     /* current simulation time after the step, seconds */
) {
    if (tstart < SS_TSTART) return 0;

    for (int l = 0; l < NLEVEL; ++l) {
        double conc_M_l = conc_fix[l*NFIX + INDSPCM];
        for (int i = 0; i < NVAR; ++i) {
            double c_new = conc_new[l*NVAR+i];
            double c_old = conc_old[l*NVAR+i];

            if (c_new < SS_CONC_MIN) continue;
            if (c_new / conc_M_l < SS_MIXRAT_MIN) continue;

            double conc_ref = fmax(fabs(c_old), fabs(c_new));
            if (fabs(c_new - c_old) / (conc_ref * dt) >= SS_RATE_MAX) return 0;
        }
    }
    return 1;
}

// Write output in the csv format
void WriteOutput_csv(
        const char *output_dir,
        double  *altitude,
        double  *conc_var,
        double  *conc_fix,
        char    spc_var_names[NVAR][MLSPCNM], 
        char    spc_fix_names[NFIX][MLSPCNM], 
        double  time_integrate, /* Time length of integration, unit: seconds */
        int     iflag_rad, // 0: do not output radiation quantity (e.g. actinic flux). 1: output radiation quantity
        double  *waves,
        double  **actinic_flux,
        int     ioutput
){
    int     i, j;
    FILE    *fp;
    char    file_path[CFG_PATH_MAX+64];
    char    buffer[50];

    if (ioutput == -2) {
        sprintf(buffer, "out_final.csv");
    } else {
        sprintf(buffer, "out_%05d.csv", ioutput);
    }

    snprintf(file_path, sizeof(file_path), "%s/%s", output_dir, buffer);
    // Open the file
    fp  = fopen(file_path, "w");
    if ( fp == NULL ) { printf("\nFATAL: cannot write %s\n", file_path); exit(EXIT_FAILURE); }
    // Write time data
    fprintf(fp, "Time (seconds):");
    fprintf(fp, "\n%13.6e", time_integrate);
    // Write data's description row
    fprintf(fp, "\nAltitude");
    for( i=0;i<NFIX;++i ){
        fprintf(fp, ",%s", spc_fix_names[i]); }
    for( i=0;i<NVAR;++i ){
        fprintf(fp, ",%s", spc_var_names[i]); }
    // Write data
    for( j=0;j<NLEVEL;++j ){
        fprintf(fp, "\n%13.6e", altitude[j]);
        for( i=0;i<NFIX;++i ){
            fprintf(fp, ",%13.6e", conc_fix[j*NFIX+i]); }
        for( i=0;i<NVAR;++i ){
            fprintf(fp, ",%13.6e", conc_var[j*NVAR+i]); }
    }
    // Close the file
    fclose(fp);
    
    if (iflag_rad) {
        if (ioutput == -2) {
            sprintf(buffer, "out_rad_final.csv");
        } else {
            sprintf(buffer, "out_rad_%05d.csv", ioutput);
        }
        snprintf(file_path, sizeof(file_path), "%s/%s", output_dir, buffer);
        
        fp  = fopen(file_path, "w");
        if ( fp == NULL ) { printf("\nFATAL: cannot write %s\n", file_path); exit(EXIT_FAILURE); }
        fprintf(fp, "Time (seconds):");
        fprintf(fp, "\n%13.6e", time_integrate);
        fprintf(fp, "\nWavelengths (nm):");
        fprintf(fp, "\n%13.6e", waves[0]);
        for (i=1;i<NWAVE13;++i) {
            fprintf(fp, ",%13.6e", waves[i]);
        }
        fprintf(fp, "\nAltitude (cm) and Actinic flux (photons/s/cm2/nm):");
        for( j=0;j<NLEVEL;++j ){
            fprintf(fp, "\n%13.6e", altitude[j]);
            for (i=0;i<NWAVE13;++i) {
                fprintf(fp, ",%13.6e", actinic_flux[j][i]);
            }
        }

        fclose(fp);
    }

}

// Write the per-level reaction rates and the budget terms of every variable species (see
// Budget_Terms in deriv_jacob.c) in the layout of the state files: a time header, then one
// column per reaction, named by its formula, and three per variable species, chem:<sp>,
// cloud:<sp> and transport:<sp>, all in cm-3 s-1.
void WriteRates_csv(
        const char *path,
        double  *altitude,
        const double *rates,        /* NLEVEL*NREACT */
        const double *chem,         /* NLEVEL*NVAR */
        const double *cloudt,       /* NLEVEL*NVAR */
        const double *transport,    /* NLEVEL*NVAR */
        char    spc_var_names[NVAR][MLSPCNM],
        char    react_names[NREACT][MLRCTNM],
        double  time
){
    int i, j;
    FILE *fp = fopen(path, "w");
    if ( fp == NULL ) { printf("\nFATAL: cannot write %s\n", path); exit(EXIT_FAILURE); }
    fprintf(fp, "Time (seconds):");
    fprintf(fp, "\n%13.6e", time);
    fprintf(fp, "\nAltitude");
    for( i=0;i<NREACT;++i ){
        /* the formula without the padding it carries in the network file */
        const char *b = react_names[i];
        while ( *b==' ' || *b=='\t' ) ++b;
        int len = (int)strlen(b);
        while ( len>0 && (b[len-1]==' ' || b[len-1]=='\t') ) --len;
        fprintf(fp, ",%.*s", len, b);
    }
    for( i=0;i<NVAR;++i ){
        fprintf(fp, ",chem:%s,cloud:%s,transport:%s", spc_var_names[i], spc_var_names[i], spc_var_names[i]); }
    for( j=0;j<NLEVEL;++j ){
        fprintf(fp, "\n%13.6e", altitude[j]);
        for( i=0;i<NREACT;++i ){
            fprintf(fp, ",%13.6e", rates[j*NREACT+i]); }
        for( i=0;i<NVAR;++i ){
            fprintf(fp, ",%13.6e,%13.6e,%13.6e", chem[j*NVAR+i], cloudt[j*NVAR+i], transport[j*NVAR+i]); }
    }
    fprintf(fp, "\n");
    fclose(fp);
}

/********
Canonicalise a reaction formula for name matching: copy src to dst dropping all whitespace and
the [ ] brackets used in Nominal-network.txt, so a formula written in an input file (e.g.
special_reactions.txt) matches regardless of the padding stored in react_names. dst must hold
strlen(src)+1 characters.
********/
void CanonReact( char *dst, const char *src ){
    int j = 0;
    for ( int i=0; src[i] != '\0'; ++i ){
        char ch = src[i];
        if ( ch==' ' || ch=='\t' || ch=='\r' || ch=='\n' || ch=='[' || ch==']' ) continue;
        dst[j++] = ch;
    }
    dst[j] = '\0';
}

/********
Find the 0-based reaction position whose formula (in react_names) matches 'formula' after
canonicalisation. Returns the position, -1 if not found, or -2 if the formula is ambiguous
(matches more than one reaction).
********/
int FindReactIndex( char react_names[NREACT][MLRCTNM], const char *formula ){
    char want[512];
    char have[MLRCTNM];
    int found = -1;
    if ( strlen(formula) >= sizeof(want) ) return -1;
    CanonReact( want, formula );
    for ( int i=0; i<NREACT; ++i ){
        CanonReact( have, react_names[i] );
        if ( strcmp(have, want) == 0 ){
            if ( found >= 0 ) return -2;
            found = i;
        }
    }
    return found;
}
