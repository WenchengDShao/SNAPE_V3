/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.

* File Name : Main.c

* Creation Date : 18-10-2024

* Last Modified : Wed 27 Nov 2024 10:52:57 AM CET

* Created By :

* Purpose :

_._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>  // for NULL
#include <math.h>
#include <string.h>

#include "headers/Parameters.h"
#include "headers/structs_integ.h"
#include "headers/config.h"
#include "headers/cloud.h"

// FUNCTIONS
#include "headers/initialize.h"
#include "headers/utils.h"
#include "headers/update_rcoef.h"
#include "headers/radiation.h"
#include "headers/deriv_jacob.h"
#include "headers/ros2.h"
#include "headers/solver_pardiso.h"

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 * TBD:
 * 1. add comments for units
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

/* What the model does at a step of the integrator (the hooks of headers/ros2.h; until 2026-11-18
 * both were written into the integrator itself). */

/* A step that is accepted: negative number densities are set to zero before it becomes the
 * state (Check_Negative reports the large ones). */
static void clamp_negative( double *y_next, const double *abs_tol, void *params )
{
    int iflag = -1;
    (void)params;
    Check_Negative(y_next, abs_tol, &iflag);
}

/* After an accepted step: one line with the step, the time and the first six variable species
 * at the print level. */
static void print_step( double h, double t, const double *y, void *params )
{
    (void)params;
    printf("%13.6e  %13.6e", h, t);
    for (int i = 0; i < 6; i++) printf("  %13.6e", y[PRINTLEVEL*NVAR+i]);
    printf("\n");
}

// MAIN
int main(int argc, char **argv)
{
    //======================================================================
    // Run configuration: every input path and the elapsed-time switch come
    // from config.ini (default) or the file named as the first argument.
    // `rates <state.csv> <rates.csv>` after it selects the rates diagnostic:
    // the state file replaces the configured initial state, its rate
    // coefficients are evaluated (special reactions and photolysis for that
    // state) and the per-level reaction rates and budget terms of every
    // variable species are written (Budget_Terms, WriteRates_csv); nothing is
    // integrated and no state file is written.
    //======================================================================
    static RunConfig cfg;
    const char *cfg_path = "config.ini", *rates_state = NULL, *rates_out = NULL;
    {
        int a = 1;
        if ( a < argc && strcmp(argv[a], "rates") != 0 ) cfg_path = argv[a++];
        if ( a < argc && strcmp(argv[a], "rates") == 0 && argc == a+3 ) {
            rates_state = argv[a+1]; rates_out = argv[a+2]; a += 3;
        }
        if ( a != argc ) {
            fprintf(stderr, "Usage: %s [config.ini] [rates <state.csv> <rates.csv>]\n"
                    "  rates: read <state.csv> (a state in the output layout) in place of the configured\n"
                    "  initial state, evaluate its rate coefficients and write the per-level reaction\n"
                    "  rates and the budget terms of every variable species to <rates.csv>; no integration.\n",
                    argv[0]);
            return EXIT_FAILURE;
        }
    }
    Read_Config( cfg_path, &cfg );
    if ( rates_state != NULL ) {
        FILE *fp_state = fopen(rates_state, "r");
        if ( fp_state == NULL ) {
            fprintf(stderr, "\nFATAL: rates: cannot open the state file %s\n", rates_state);
            return EXIT_FAILURE;
        }
        fclose(fp_state);
        snprintf(cfg.initial_state, sizeof(cfg.initial_state), "%s", rates_state);
    }
    Print_Config( &cfg );
    if ( rates_state != NULL )
        printf("rates diagnostic: state %s -> %s (no integration)\n", rates_state, rates_out);

    char    spc_fix_names[NFIX][MLSPCNM];   /* Names of fixed speceis */
    char    spc_var_names[NVAR][MLSPCNM];   /* Names of variable species */
    char    react_names[NREACT][MLRCTNM];   /* The formula of every reaction, by reaction position */
//    char*   names_atom_balance[NMASS];  // Names of atoms that are checked for mass balance 
    
    double  *conc_var;      /* Concentration of variable species, unit: cm-3 */
    double  *conc_old;      /* Snapshot of conc_var before each inner step, for steady-state check */
    double  *conc_fix;      /* Concentration of fixed species, unit: cm-3 */
    /* The rate coefficients belong to the column system (headers/deriv_jacob.h, since 2026-11-18),
     * declared where it is built below. */
    
    /* The radiation scheme keeps its own tables, wavelength grid and fluxes (headers/radiation.h,
     * since 2026-11-17): main() holds one Radiation, declared where it is read below. */

    double  *altitude;         /* Altitude at the level center, unit: cm. TBD: will change it to SI unit later */
    double  *alt_interf;        /* Altitude at the interface, unit: cm. */
    double  *temperature;       /* Temperature, unit: K */
    double  *pressure;          /* Pressure, unit: Pa */
    double  *Kzz;               /* Diffusion coefficient, unit: cm2/s */
    
    double  tstart;             /* Integration start time */
    double  tend;               /* Integration end time */
    double  dt;                 /* Integration step */
    double  atol;               /* Absolute tolerance */
    double  rtol;               /* Relative tolerance */
    
    double  A0_2B[NTWOBODY], B0_2B[NTWOBODY], C0_2B[NTWOBODY];               /* Coefficients for two-body reactions */
    double  A0_3B[NTHREEBODY], B0_3B[NTHREEBODY], C0_3B[NTHREEBODY];        /* Coefficients for three-body reactions */
    double  Ainf_3B[NTHREEBODY], Binf_3B[NTHREEBODY], Cinf_3B[NTHREEBODY];  /* Coefficients for three-body reactions */
    int     branch_ind[NPHOTO]; /* Branch index for photolysis */
    
    double  *Phi_top;           /* Top boundary mass fluxes of variable species, unit: cm-2 s-1 */
    double  *Phi_bottom;        /* Bottom boundary mass fluxes of variable species, unit: cm-2 s-1 */
    int     *ind_fix_bottom;        /* Indexes for species that has a fixed mixing ratio at the bottom boudnary */

    LinearSolver solver;     /* The linear solver of the integrator's steps: PARDISO (headers/solver_pardiso.h) */
    const Ros2Hooks hooks = { clamp_negative, print_step, NVAR };   /* what the model does at a step */
    SpecialReactions special; /* Special reactions read from input/special_reactions.txt */

    int i,j;

    //======================================================================
    // Some of parameters:
    //      TBD: maybe make them macros?
    //======================================================================

    // Time range for simulation. Units: seconds.
    tstart  = 0.0;
    //tend    = tstart + (12.0*3600.0);
    //dt      = 1.0e3;
    // Set min & max step size 
    // TBD: currently not using them, will add this function later
    double stepmin = 1.0e-11;
    double stepmax = 1.0e+14;
    // Set relative & absolute tolerances
    // TBD: use an atol vector to have different absolute tolerances for different species.
    rtol    = 1.0e-6;
    atol    = 1.0e-6;

    //======================================================================
    // Initialization
    //======================================================================

    // Memory allocation
    altitude    = (double*)malloc(NLEVEL * sizeof(double));
    alt_interf  = (double*)malloc(NINTERF * sizeof(double));
    temperature = (double*)malloc(NLEVEL * sizeof(double));
    pressure    = (double*)malloc(NLEVEL * sizeof(double));
    Kzz         = (double*)malloc(NINTERF * sizeof(double)); /* Kzz is located at the interface */
    /* conc_var and conc_fix have NLEVEL as the row dimension. 
     * ( C programming is row-major. ) */
    conc_var    = (double*)malloc(NLEVEL * NVAR * sizeof(double));
    conc_old    = (double*)malloc(NLEVEL * NVAR * sizeof(double));
    conc_fix    = (double*)malloc(NLEVEL * NFIX * sizeof(double));

    Phi_top     = (double*)malloc(NVAR * sizeof(double));
    Phi_bottom  = (double*)malloc(NVAR * sizeof(double));
    ind_fix_bottom  = (int*)malloc(NFIXBOTTOM * sizeof(int));

    // The readers of the run inputs, one per kind of file, each handed the path it reads
    // (headers/initialize.h, docs/adr/0018; one routine with 25 parameters, Initialize, until
    // 2026-11-18). The order matters where a reader needs what an earlier one read: the state
    // needs the species names, the boundary files the M of the state.
    printf("\nDebug Initialize:");
    Check_Network_Hash( cfg.species_names, cfg.reactions, cfg.file );
    Read_Species_Names( cfg.species_names, spc_var_names, spc_fix_names );
    Read_Network( cfg.reactions, react_names,
                  A0_2B, B0_2B, C0_2B,
                  A0_3B, B0_3B, C0_3B,
                  Ainf_3B, Binf_3B, Cinf_3B,
                  branch_ind );
    Read_Atmosphere( cfg.altitude, cfg.profile, altitude, alt_interf, temperature, pressure, Kzz );
    Read_State( cfg.initial_state, cfg.reset_time_elapsed, spc_var_names, spc_fix_names,
                conc_var, conc_fix, &tstart );
    Read_Boundary( cfg.top_flux, cfg.bottom_flux, cfg.bottom_vmr, spc_var_names, spc_fix_names,
                   conc_fix, conc_var, Phi_top, Phi_bottom, ind_fix_bottom );
    // Special reactions: rate laws that post-process the base Arrhenius coefficients
    Read_Special_Reactions( cfg.special_reactions, spc_var_names, spc_fix_names, react_names, &special );
    // Cloud scheme: the condensible pairs compiled in from the network's condensation block,
    // their SVP curves ([cloud] svp) and, for Scheme 1, the nuclei profile and the solution
    // tables; everything that depends only on the fixed profiles is evaluated once here.
    // Read_Cloud takes what it reads, not the run configuration (docs/adr/0017), so the
    // standalone test builds its schemes by the same call. M per level comes from the state.
    static CloudScheme cloud;
    {
        double nM[NLEVEL];
        int l;
        for ( l=0;l<NLEVEL;++l ) nM[l] = conc_fix[l*NFIX + INDSPCM];
        Read_Cloud( cfg.cloud_scheme, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn,
                    cfg.solution_dir, cfg.reactions, spc_var_names, temperature, nM, altitude,
                    alt_interf, ind_fix_bottom, &cloud );
    }
    Print_Cloud( &cloud, spc_var_names );
    // int iflag;
    //Check_Negative(conc_var, &iflag); 
    //Check_Negative_fix(conc_fix, &iflag); 
    //fprintf(stderr, "\nInitial check finished\n");

    // Radiation scheme: the wavelength grid, the stellar flux, the absorber list with its cross
    // sections and temperature sets, the photolysis tables; its diffuse field starts at zero and
    // is carried from one Radiation_Update to the next (headers/radiation.h). It is handed what it
    // reads, not the run configuration.
    static Radiation rad;
    Read_Radiation( cfg.stellar_flux, cfg.cross_section_list, cfg.cross_section_dir,
                    cfg.slant_angle, cfg.diurnal_factor, cfg.bottom_albedo,
                    spc_var_names, spc_fix_names, branch_ind,
                    temperature, altitude, alt_interf,
                    &rad );

/*    
    printf("Stoichiometric numbers for variable species as reactants (NREACT, NVAR): \n");
    for( i=0;i<NREACT;i++ ){
        printf("\n");
    }
    printf("Stoichiometric numbers for fixed species as reactants (NREACT, NFIX):\n");
    for( i=0;i<NREACT;i++ ){
        printf("\n");
    }
*/

    // The column system (headers/deriv_jacob.h, docs/adr/0019): the equations that are integrated.
    // Its set-up computes everything the fixed profiles decide: the base rate coefficients (pure
    // Arrhenius: two-body k and three-body k0), the layer thicknesses and the diffusion
    // coefficients at the interfaces, the pattern of the column-wide Jacobian (the generated
    // per-level chemistry pattern tiled over the levels plus the vertical couplings). It keeps
    // the special reactions, the boundary values, the cloud scheme and the radiation scheme; its
    // refresh brings the rate coefficients to a state.
    static ColumnSystem column;
    Column_Setup( &column,
                  A0_2B, B0_2B, C0_2B,
                  A0_3B, B0_3B, C0_3B,
                  Ainf_3B, Binf_3B, Cinf_3B,
                  &special,
                  temperature, altitude, alt_interf, Kzz,
                  conc_fix,
                  Phi_top, Phi_bottom, ind_fix_bottom,
                  &cloud, &rad );
    printf("\nNumber of non-zero values in Jacobian matrix: %d, ratio is %f\n", column.nnz, 
            1.0*column.nnz/(NLEVEL*NVAR*NLEVEL*NVAR) );

    if ( rates_out != NULL ) {
        // Rates diagnostic: refresh the rate coefficients for the state as read, evaluate its
        // reaction rates and budget terms, write them and stop. Nothing is integrated, so no
        // linear solver is set up (until 2026-11-18 this was an early return inside the time loop).
        int nsweep = Column_Refresh( &column, conc_var );
        double *rates     = (double*)malloc(NLEVEL*NREACT * sizeof(double));
        double *chem      = (double*)malloc(NLEVEL*NVAR * sizeof(double));
        double *cloudt    = (double*)malloc(NLEVEL*NVAR * sizeof(double));
        double *transport = (double*)malloc(NLEVEL*NVAR * sizeof(double));
        Budget_Terms( tstart, conc_var, &column, rates, chem, cloudt, transport );
        WriteRates_csv( rates_out, altitude, rates, chem, cloudt, transport,
                        spc_var_names, react_names, tstart );
        printf("\nrates diagnostic: wrote %s (time %13.6e s; the diffuse field converged in %d pairs of sweeps)\n\nEND OF PROGRAM!\n", rates_out, tstart, nsweep);
        free(rates); free(chem); free(cloudt); free(transport);
        return EXIT_SUCCESS;
    }

    //=============================================================================================
    // The linear solver of the integrator's steps, on the pattern of the column system's Jacobian
    // (it does not change during a run). Its analysis is run once, inside the time loop after
    // the first refresh, because it needs a Jacobian (ros2_prepare).
    //=============================================================================================
    int n;
    n = NLEVEL*NVAR;
    Pardiso_Solver_Create( &solver, n, column.nnz, column.xa, column.asub );
    
    //=============================================================================================
    // Time loop
    //=============================================================================================
    // Save initial data (not in the rates diagnostic: it must not touch the output directory)
    if ( rates_out == NULL )
    WriteOutput_csv(
            cfg.output_dir,
            altitude, conc_var, conc_fix,
            spc_var_names, spc_fix_names,
            tstart, 
            0, rad.waves, rad.actinic_flux,
            -1 
    );

    // Print data to stdout
    printf("\nPrint some results at %lf km:", altitude[PRINTLEVEL]/1.0e5);
    printf("\n%13s  %13s", "Step [s]", "Time [s]");
    for( i=0;i<6;++i ) printf( "  %13s", spc_var_names[i] );
    printf("\n");

    double abs_tol[(NLEVEL*NVAR)];
    //printf("\nAbsolute tolerances:\n");
    for (i=0;i<NLEVEL;++i) {
        for (j=0;j<NVAR;++j) {
            abs_tol[i*NVAR+j] = conc_fix[i*NFIX+INDSPCM]*1.0e-15;
        }
        //printf("%13.6e ",abs_tol[i*NVAR]);
    }
    //printf("\n");

    int k;
    int inner_loop, max_loop;
    int count = 0;
    int ss_reached = 0;
    for (k=0;k<15;++k)
    { // ===============================TOP of k loop==============================================

    // For k loop, integrate to 10^k seconds
    tend = pow(10.0, k); // seconds
    //tend = 43285.12239546042; // seconds
    if (tend<=tstart) continue;

    // Set up how frequent to update radiation
    if (k<10) {
        max_loop = 100;
    } else if (k<15) {
        max_loop = 10;
    } else if (k<20) {
        max_loop = 1;
    }

    // Calculate step size for a inner loop
    dt = (tend - tstart)/max_loop;
    // Inner loop is used because we want to update radiation more
    // frequently.
    for (inner_loop=0;inner_loop<max_loop;++inner_loop)
    { //+++++++++++++++++++++++++TOP of inner loop+++++++++++++++++++++++++++++++++++
    // For inner loop, integrate to some time
    tend = tstart + dt;

    // Refresh the rate coefficients for the state of the moment: the base coefficients, the
    // special reactions in file order, the radiation scheme's photolysis coefficients. They
    // stay frozen during the integration of this inner step.
    Column_Refresh( &column, conc_var );
    if (count==0) 
    { //--------------Get symbolic analysis data for only one time-------------
        /* The Jacobian of the start state with the coefficients just refreshed, the matrix
         * I/(gamma*dt)-J for dt = 1e-7 seconds (chosen to make it diagonal-dominant; TBD: find a
         * proper dt for a specific problem), and the solver's symbolic factorization on it. */
        if ( ros2_prepare( &chem_jac, tstart, conc_var, &solver, &column ) ) {
            return 1;   }

        ++count;
    }//---------------------End of symbolic analysis data----------------------

    // Integrate over time
    memcpy(conc_old, conc_var, NLEVEL * NVAR * sizeof(double));
    // The cloud scheme is part of the column system (chem_f and chem_jac call it), so the
    // integrator needs nothing more.
    ros2_integrate( &chem_f, &chem_jac,
            conc_var, &tstart, tend, dt, stepmin, stepmax, abs_tol, rtol, (NLEVEL*NVAR), &solver, &hooks, &column );

    if (CheckSteadyState(conc_old, conc_var, conc_fix, dt, tstart)) {
        printf("\nSteady state reached at t = %13.6e s (k=%d, inner_loop=%d)\n",
                tstart, k, inner_loop);
        WriteOutput_csv(
                cfg.output_dir,
                altitude, conc_var, conc_fix,
                spc_var_names, spc_fix_names,
                tstart,
                1, rad.waves, rad.actinic_flux,
                -2
        );
        ss_reached = 1;
        break;
    }

    } //++++++++++++++++++++++++++BOTTOM of inner loop+++++++++++++++++++++++++
    if (ss_reached) break;

    printf("\nStep %d done!\n", k);
    fprintf(stderr, "\nStep %d done!\n", k);

    WriteOutput_csv(
            cfg.output_dir,
            altitude, conc_var, conc_fix,
            spc_var_names, spc_fix_names,
            tstart, 
            1, rad.waves, rad.actinic_flux,
            k                      
    );
    
    } //========================================BOTTOM of k loop===================================
    
    //=============================================================================================
    // Clean up the linear solver (PARDISO's memory and the two value arrays of the matrix)
    //=============================================================================================
    solver.release( &solver );

    //=============================================================================================
    // Clean up
    //=============================================================================================
    
    // Free memory
    Free_Radiation( &rad );
    free(altitude);
    free(alt_interf);
    free(temperature);
    free(pressure);
    free(Kzz);
    free(conc_fix);
    free(conc_var);
    free(conc_old);
    free(Phi_top);
    free(Phi_bottom);
    free(ind_fix_bottom);

    Free_Column( &column );     /* the rate coefficients and the Jacobian's pattern */

    
//    // Close the MONITOR output file
    printf("\nEND OF PROGRAM!\n");
//
//    // Test printout
//     printf("%e %e %e %e %d \n", A0_2B[0], B0_3B[1], C0_3B[2], Ainf_3B[3], branch_ind[4]);
//    // printf("Variable species: %s \n", spc_var_names[1]);
//    // printf("Reaction [%d]: %s \n", 5+1, react_names[5]);
//    
    return 0;
}
