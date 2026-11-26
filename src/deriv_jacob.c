/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.

* File Name : deriv_jacob.c

* Purpose : The column system (headers/deriv_jacob.h, docs/adr/0019): the ODE right-hand side and
*           Jacobian of the whole column, the rate coefficients they use and the refresh that
*           brings those to a state.
*           Chemistry comes from the generated kernels in headers/network_generated.h
*           (produced by tools/gen_snape_kernels.py from the network input files). This
*           file adds the cloud scheme's exchange term and, for Scheme 1, the settling of
*           the droplet constituents (cloud.c), vertical eddy diffusion, the boundary
*           fluxes and the bottom pinning, and builds the pattern of the column-wide CSR
*           Jacobian, whose layout is stated in headers/jacobian_layout.h.
*           Until 2026-11-18 the rate coefficients were refreshed by a block of main()'s time
*           loop and the transport coefficients computed inline in main(); the arithmetic
*           here is that code, line for line.

_._._._._._._._._._._._._._._._._._._._._.*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "headers/Parameters.h"
#include "headers/structs_integ.h"
#include "headers/deriv_jacob.h"
#include "headers/update_rcoef.h"
#include "headers/config.h"
#include "headers/cloud.h"
#include "headers/network_generated.h"

_Static_assert(GEN_NVAR == NVAR && GEN_NFIX == NFIX && GEN_NREACT == NREACT && GEN_NPHOTO == NPHOTO,
               "network_generated.h was built for different counts than Parameters.h; run `make generate`");

/* The pattern of the column-wide Jacobian in the layout of headers/jacobian_layout.h: row
 * r = k*NVAR+m holds the entry for column (k-1, m) if k > 0, the level's chemistry entries (the
 * generated per-level pattern row m shifted by k*NVAR), and the entry for column (k+1, m) if
 * k < NLEVEL-1. */
void Column_Pattern( int *nnz, int **xa_out, int **asub_out )
{
    int k, m, s, c = 0;
    int *xa, *asub;
    *nnz  = NLEVEL*NNZ_LEV + 2*NVAR*(NLEVEL-1);
    xa    = (int *)malloc( (NLEVEL*NVAR+1) * sizeof(int) );
    asub  = (int *)malloc( (*nnz) * sizeof(int) );
    if ( xa == NULL || asub == NULL ) { fprintf(stderr, "\nFATAL: Column_Pattern: out of memory\n"); exit(EXIT_FAILURE); }
    for( k=0;k<NLEVEL;++k ){
        for( m=0;m<NVAR;++m ){
            xa[k*NVAR+m] = c;
            if( k>0 ) asub[c++] = (k-1)*NVAR + m;
            for( s=gen_xa_lev[m]; s<gen_xa_lev[m+1]; ++s ) asub[c++] = k*NVAR + gen_asub_lev[s];
            if( k<NLEVEL-1 ) asub[c++] = (k+1)*NVAR + m;
        }
    }
    xa[NLEVEL*NVAR] = c;
    if( c != *nnz ){
        fprintf(stderr, "\nFATAL: Column_Pattern: filled %d slots but expected nnz=%d\n", c, *nnz);
        exit(EXIT_FAILURE);
    }
    *xa_out = xa; *asub_out = asub;
}

void Column_Setup(
        ColumnSystem *col,
        double  *A0_2B, double *B0_2B, double *C0_2B,
        double  *A0_3B, double *B0_3B, double *C0_3B,
        double  *Ainf_3B, double *Binf_3B, double *Cinf_3B,
        const SpecialReactions *special,
        const double *temperature,
        const double *altitude,
        const double *alt_interf,
        const double *Kzz,
        const double *conc_fix,
        const double *Phi_top,
        const double *Phi_bottom,
        const int    *ind_fix_bottom,
        const CloudScheme *cloud,
        Radiation *rad
){
    int i;
    double dzi[NINTERF];
    double val_tmp;

    memset(col, 0, sizeof(*col));
    col->special  = *special;
    col->conc_fix = conc_fix;
    col->cloud    = cloud;
    col->rad      = rad;
    for( i=0;i<NLEVEL;++i ){ col->temperature[i] = temperature[i]; }
    for( i=0;i<NVAR;++i ){ col->Phi_top[i] = Phi_top[i]; col->Phi_bottom[i] = Phi_bottom[i]; }
    for( i=0;i<NFIXBOTTOM;++i ){ col->ind_fix_bottom[i] = ind_fix_bottom[i]; }

    col->k_base  = (double*)calloc((size_t)NLEVEL * NREACT, sizeof(double));
    col->k_coef  = (double*)calloc((size_t)NLEVEL * NREACT, sizeof(double));
    col->Ainf_3B = (double*)malloc((NTHREEBODY+1) * sizeof(double));
    col->Binf_3B = (double*)malloc((NTHREEBODY+1) * sizeof(double));
    col->Cinf_3B = (double*)malloc((NTHREEBODY+1) * sizeof(double));
    if ( col->k_base == NULL || col->k_coef == NULL || col->Ainf_3B == NULL || col->Binf_3B == NULL || col->Cinf_3B == NULL ) {
        fprintf(stderr, "\nFATAL: Column_Setup: out of memory\n");
        exit(EXIT_FAILURE);
    }
    for( i=0;i<NTHREEBODY;++i ){ col->Ainf_3B[i] = Ainf_3B[i]; col->Binf_3B[i] = Binf_3B[i]; col->Cinf_3B[i] = Cinf_3B[i]; }

    // Base rate coefficients (pure Arrhenius: two-body k and three-body k0), one row per level.
    // Special reactions (Lindemann fall-off, reverse-from-equilibrium, ...) are applied to a
    // copy of these rows every time the rate coefficients are refreshed (Column_Refresh).
    for( i=0;i<NLEVEL;++i ) {
        Update_RCOEF(   A0_2B, B0_2B, C0_2B,
                        A0_3B, B0_3B, C0_3B,
                        temperature[i],
                        (col->k_base +i*NREACT)                                             );
    }

    // dz is difference between interfaces, unit: cm
    col->dz[0] = alt_interf[1] - alt_interf[0]; /* No solid surface */
    for( i=1;i<NLEVEL;++i ){
        col->dz[i] = alt_interf[i+1] - alt_interf[i]; }
    // dzi is difference between layer representative points, unit: cm
    dzi[0] = 2.0*( altitude[0] - alt_interf[0] ); /* No solid surface */
    for( i=1;i<NLEVEL;++i ){
        dzi[i] = altitude[i] - altitude[i-1]; }
    dzi[NINTERF-1] = 2.0*( alt_interf[NINTERF-1] - altitude[NLEVEL-1] );
    // Flux can be caculated as:
    //      Phi[j+1/2] = Phi_coef[j+1/2] * ( spc_numden[j+1]/atmp_numden[j+1] -
    //          spc_numden[j]/atmp_numden[j] )
    col->Phi_coef[0]     = 0.0; // Zero flux at bottom, but this value may not be used
    for( i=1;i<(NINTERF-1);++i ){
        // val_tmp is the number density of atmosphere at interface #i
        val_tmp = 0.5 * (conc_fix[i*NFIX+INDSPCM] + conc_fix[(i-1)*NFIX+INDSPCM]);
        col->Phi_coef[i] = -1.0*Kzz[i]*val_tmp/dzi[i];
    }
    col->Phi_coef[NINTERF-1]     = 0.0; // Zero flux at top, but this value may not be used

    // Sparsity pattern of the column-wide Jacobian: the generated per-level chemistry pattern
    // tiled over the levels plus the vertical-diffusion couplings.
    Column_Pattern( &col->nnz, &col->xa, &col->asub );
}

void Free_Column( ColumnSystem *col )
{
    free(col->k_base);  col->k_base  = NULL;
    free(col->k_coef);  col->k_coef  = NULL;
    free(col->Ainf_3B); col->Ainf_3B = NULL;
    free(col->Binf_3B); col->Binf_3B = NULL;
    free(col->Cinf_3B); col->Cinf_3B = NULL;
    free(col->xa);      col->xa      = NULL;
    free(col->asub);    col->asub    = NULL;
}

/* The rate coefficients for the state y: (1) a fresh copy of the base coefficients, (2) the
 * special reactions level by level, in file order, each row reading what the copy and the
 * earlier rows hold (Update_RCOEF_Special needs the base values on entry, which is why the copy
 * is made every time), (3) the photolysis coefficients, positions NTWOBODY+NTHREEBODY to
 * NREACT-1, by the radiation scheme for this state. */
int Column_Refresh( ColumnSystem *col, const double *y )
{
    int i, j;
    double *k_coef = col->k_coef;
    const double *k_coef_ini = col->k_base;

    for( i=0;i<NLEVEL;++i ){
       for( j=0;j<(NTWOBODY+NTHREEBODY);++j ){
           k_coef[i*NREACT+j] = k_coef_ini[i*NREACT+j];
       }
    }
    for( i=0;i<NLEVEL;++i ) {
        Update_RCOEF_Special(   col->Ainf_3B, col->Binf_3B, col->Cinf_3B,
                                col->temperature[i],
                                (y+i*NVAR), (col->conc_fix+i*NFIX),
                                (k_coef     +i*NREACT),
                                &col->special                                                );
    }
    // Update photochemical k_coef (index from NTWOBODY+NTHREEBODY to NREACT-1): the radiation
    // scheme for the state of the moment (layer optics, two-stream solve, wavelength integration)
    if ( col->rad == NULL ) return 0;
    return Radiation_Update( col->rad, y, col->conc_fix, k_coef );
}

// Derivatives function routine to compute the ODE RHS function f(t,y).
void
chem_f (double t, double *y, double *ydot, void *params)
{
    (void)(t); /* avoid unused parameter warning */

    ColumnSystem *col = (ColumnSystem *)params;

    int k, i;

    // Use local pointers
    const double *k_coef      = col->k_coef;
    const double *conc_fix    = col->conc_fix;
    const double *Phi_coef    = col->Phi_coef;
    const double *dz          = col->dz;
    const double *Phi_top     = col->Phi_top;
    const double *Phi_bottom  = col->Phi_bottom;
    const int *ind_fix_bottom = col->ind_fix_bottom;
    const CloudScheme *cloud  = col->cloud;

    // First, the reaction terms, level by level (gen_chem_rhs assigns every ydot of the level),
    // then the cloud scheme's condensation/evaporation exchange, which accumulates into them
    // (which pair gets which term, and that scheme = none means none, is the cloud module's
    // rule alone: no gate here since 2026-11-17).
    // y and ydot data storage order: NLEVEL * (NVAR), NVAR is most inner dimension
    for (k=0;k<NLEVEL;++k) {
        gen_chem_rhs( (k_coef+k*NREACT), (y+k*NVAR), (conc_fix+k*NFIX), (ydot+k*NVAR) );
        Cloud_Rhs_Level( cloud, k, (y+k*NVAR), (ydot+k*NVAR) );
    }

    // Second, calculate diffusion terms
    double Phi_p, Phi_m; // Flux at upper (+1/2) and lower (-1/2) interfaces, unit: cm-2 s-1
    double y_up, y_down, y_middle;  // Local variables to store y values
    double M_up, M_down, M_middle;  // Local variables to store atmospheric number density values
    // Flux can be caculated as:
    //      Phi[j+1/2] = Phi_coef[j+1/2] * ( spc_numden[j+1]/atmp_numden[j+1] -
    //          spc_numden[j]/atmp_numden[j] )
    for( k=0;k<NLEVEL;++k ){
        M_middle    = conc_fix[k*NFIX+INDSPCM];
        M_up        = (k==(NLEVEL-1)) ? conc_fix[k*NFIX+INDSPCM] : conc_fix[(k+1)*NFIX+INDSPCM];
        M_down      = (k==0) ? conc_fix[k*NFIX+INDSPCM] : conc_fix[(k-1)*NFIX+INDSPCM];
        for( i=0;i<NVAR;++i ){
            // TBD: change these judgements, y_up = (k==(NLEVEL-1)) ? value1 : value2
            // and y_down = (k==0) ? value1 : value2, according to boundary conditions
            y_middle    = y[k*NVAR + i];
            if( k==(NLEVEL-1) ){ // Top layer
                Phi_p   = Phi_top[i];
            } else {
                y_up    = y[(k+1)*NVAR + i];
                Phi_p   = Phi_coef[k+1] * ( y_up/M_up - y_middle/M_middle );
            }
            if( k==0 ){ // Bottom layer
                Phi_m   = Phi_bottom[i];
            } else {
                y_down  = y[(k-1)*NVAR + i];
                Phi_m   = Phi_coef[k] * ( y_middle/M_middle - y_down/M_down );
            }

            // diffusion term = -1.0 * (Phi_p - Phi_m) / dz
            ydot[k*NVAR + i] += (Phi_m - Phi_p) / dz[k];
        }
    }

    // Third, Scheme 1's settling of the droplet constituents (a flux between levels like the
    // diffusion; a no-op for the other schemes)
    Cloud_Settling_Rhs( cloud, y, ydot );

    // Fourth, apply the fixed mixing ratio at the bottom boundary for NFIXBOTTOM species
    for( i=0;i<NFIXBOTTOM;++i ){
        ydot[ (ind_fix_bottom[i]) ] = 0.0;    }
}

// Jacobian routine to compute J(t,y) = df/dy in the CSR layout of headers/jacobian_layout.h.
void chem_jac(
        double t, double *y, double *J_data, void *params
){
    (void)(t); /* avoid unused parameter warning */
    ColumnSystem *col = (ColumnSystem *)params;

    int i, k, m, r;

    // Use local pointers
    const double *k_coef      = col->k_coef;
    const double *conc_fix    = col->conc_fix;
    const double *Phi_coef    = col->Phi_coef;
    const double *dz          = col->dz;
    const int *ind_fix_bottom = col->ind_fix_bottom;
    const int *xa             = col->xa;
    const CloudScheme *cloud  = col->cloud;

    // Chemistry: the generated per-level block (plus the cloud scheme's exchange term, which
    // accumulates into the slots of the condensible pairs), scattered row by row into the
    // column layout. Every chemistry slot is assigned by gen_chem_jac, so no zeroing pass is
    // needed.
    double Jlev[NNZ_LEV];
    for (k=0;k<NLEVEL;++k) {
        gen_chem_jac( (k_coef+k*NREACT), (y+k*NVAR), (conc_fix+k*NFIX), Jlev );
        Cloud_Jac_Level( cloud, k, (y+k*NVAR), Jlev );
        for( m=0;m<NVAR;++m ){
            memcpy( J_data + Jac_Slot_Chem(xa, k, m), Jlev + gen_xa_lev[m],
                    (size_t)(gen_xa_lev[m+1] - gen_xa_lev[m]) * sizeof(double) );
        }
    }

    // Diffusion: column (k,i) couples rows (k,i), (k-1,i) and (k+1,i). The off-level slots
    // receive exactly one contribution each, so they are assigned; the diagonal accumulates.
    // TBD: note the following formulae apply to a constant or zero flux at top and bottom, so
    // if boundary conditions are not this type, I may need to update this.
    double M_middle;
    for( k=0;k<NLEVEL;++k ){
        M_middle    = conc_fix[k*NFIX+INDSPCM];
        for( i=0;i<NVAR;++i ){
            // J[(k,i)][(k,i)]
            J_data[ Jac_Slot_Diag(xa, k, i) ] +=
                ( Phi_coef[k] + Phi_coef[k+1] ) / (M_middle*dz[k]);
            // J[(k-1,i)][(k,i)]: in row (k-1,i), the slot of the level above
            if ( k != 0 ){
                J_data[ Jac_Slot_Above(xa, k-1, i) ] =
                    ( -1.0*Phi_coef[k]/M_middle )/dz[k-1];
            }
            // J[(k+1,i)][(k,i)]: in row (k+1,i), the slot of the level below
            if ( k != (NLEVEL-1) ){
                J_data[ Jac_Slot_Below(xa, k+1, i) ] =
                    ( Phi_coef[k+1]*-1.0/M_middle )/dz[k+1];
            }
        }
    }

    // Scheme 1 settling: accumulates into the diagonal and the off-level slots the diffusion
    // assigned above (a no-op for the other schemes).
    Cloud_Settling_Jac( cloud, y, J_data, xa );

    // Species with a fixed mixing ratio at the bottom boundary: zero their whole row (level 0)
    for( i=0;i<NFIXBOTTOM;++i ){
        r = 0*NVAR + ind_fix_bottom[i]; // 0 suggests the bottom layer
        for( m=xa[r]; m<xa[r+1]; ++m ){
            J_data[m] = 0.0;
        }
    }
}

/* Budget of every variable species at the state y, for the `rates` diagnostic of main.c:
 *   rates[k*NREACT + r]   = rate of reaction r at level k, k_r times its reactant
 *                           concentrations (gen_react_rates), cm-3 s-1;
 *   chem[k*NVAR + m]      = net chemistry of species m (gen_chem_rhs);
 *   cloudt[k*NVAR + m]    = the cloud scheme's exchange term (negative for a condensing
 *                           vapour; zero without a scheme);
 *   transport[k*NVAR + m] = the rest of the full right-hand side (chem_f): eddy diffusion,
 *                           the boundary fluxes and Scheme 1's settling. At level 0 a species
 *                           pinned at the bottom has a zero right-hand side, so there this
 *                           column is the residual that keeps it fixed.
 * chem + cloudt + transport is the right-hand side the integrator sees, zero at steady state.
 * Uses the rate coefficients of the last Column_Refresh (the caller refreshes them for y). */
void Budget_Terms( double t, double *y, ColumnSystem *col,
                   double *rates, double *chem, double *cloudt, double *transport )
{
    int k, i;
    const CloudScheme *cloud = col->cloud;
    for( k=0;k<NLEVEL;++k ){
        gen_react_rates( (col->k_coef+k*NREACT), (y+k*NVAR), (col->conc_fix+k*NFIX), (rates+k*NREACT) );
        gen_chem_rhs( (col->k_coef+k*NREACT), (y+k*NVAR), (col->conc_fix+k*NFIX), (chem+k*NVAR) );
        for( i=0;i<NVAR;++i ) cloudt[k*NVAR+i] = 0.0;
        Cloud_Rhs_Level( cloud, k, (y+k*NVAR), (cloudt+k*NVAR) );
    }
    chem_f( t, y, transport, col );
    for( i=0;i<NLEVEL*NVAR;++i ) transport[i] -= chem[i] + cloudt[i];
}
