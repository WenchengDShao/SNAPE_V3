#ifndef SNAPE_INITIALIZE_H
#define SNAPE_INITIALIZE_H

#include "Parameters.h"
#include "structs_integ.h"

/* The readers of the network, the atmosphere, the state and the boundary files (initialize.c;
 * docs/adr/0018, 2026-11-18). One function per kind of file. Each takes the path it reads and
 * what it fills, not the run configuration, so main(), a test and a tool make the same calls
 * (until that day one routine, Initialize, read all of them through 25 parameters). main() calls
 * them in the order they stand here: the boundary reader needs the species names and the M of
 * the state, the state reader the species names. Each prints what it read and stops the run,
 * with the file and where there are lines the line, on anything it cannot read as what it
 * expects (headers/text_input.h has the rules they share). */

/* The staleness guard: stop unless network_generated.h was generated from these two files
 * (config_file is only named in the message). */
void Check_Network_Hash( const char *species_file, const char *network_file, const char *config_file );

/* The species list: a "variable species:" block of NVAR names, then a "fixed species:" block of
 * NFIX names (M at INDSPCM). */
void Read_Species_Names(
        const char *path,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM]
);

/* The reaction network: the formulas (react_names, by reaction position), the Arrhenius
 * parameters of the two-body reactions and of the low- and high-pressure limits of the
 * three-body ones, and the branch column of each photolysis. */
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
);

/* The altitude grid (NLEVEL level centres, cm; the interfaces alt_interf, NINTERF, are derived)
 * and the profile on it: pressure (Pa on return; dyn cm-2 in the file), temperature (K) and the
 * eddy diffusion coefficient, which is handed back on the interfaces (Kzz, NINTERF, cm2 s-1). */
void Read_Atmosphere(
        const char *altitude_file,
        const char *profile_file,
        double  *altitude,
        double  *alt_interf,
        double  *temperature,
        double  *pressure,
        double  *Kzz
);

/* A state file (the layout WriteOutput_csv writes): the number densities of every species on the
 * levels, columns matched by name, and the elapsed time (*time; zero when reset_time_elapsed). */
void Read_State(
        const char *path,
        int     reset_time_elapsed,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        double  *conc_var,  /* NLEVEL*NVAR */
        double  *conc_fix,  /* NLEVEL*NFIX */
        double  *time
);

/* The three boundary files: the fluxes at the top and at the bottom (Phi_top, Phi_bottom, NVAR,
 * cm-2 s-1, positive upward, zero where no file names the species) and the species pinned at
 * the bottom (ind_fix_bottom, NFIXBOTTOM; their number density at level 0 is written into
 * conc_var as the file's mixing ratio times the M that conc_fix holds there). */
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
);

/* The readers of the radiation scheme: Read_Radiation of radiation.h (Initialize_Photo until 2026-11-17). */

/* Read the special reactions file into sp; references are resolved to positions by name. */
void Read_Special_Reactions(
        const char *path,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        char    react_names[NREACT][MLRCTNM],
        SpecialReactions *sp
);

#endif /* SNAPE_INITIALIZE_H */
