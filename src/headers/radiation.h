#ifndef SNAPE_RADIATION_H
#define SNAPE_RADIATION_H

#include "Parameters.h"

/* The radiation scheme (src/radiation.c, docs/adr/0016; since 2026-11-17): the two-stream
 * calculation that turns a state of the column into the actinic flux at every level and
 * wavelength and, from it, the photolysis rate coefficients. Until that day it was the routine
 * Update_RCOEF_Photo of update_rcoef.c with the reader Initialize_Photo of initialize.c, and
 * main() held its tables, its wavelength grid and its fluxes; the numbers are unchanged, bit for
 * bit.
 *
 * FOR THE MODEL the scheme is one value and three calls:
 *     static Radiation rad;
 *     Read_Radiation( ..., &rad );                                    once, at start-up
 *     nsweep = Radiation_Update( &rad, conc_var, conc_fix, k_coef );  at every refresh
 *     Free_Radiation( &rad );
 * and two things to read for the output files: rad.waves and rad.actinic_flux. Nothing else of
 * a Radiation is the caller's business: its tables, the layer optics and the diffuse field it
 * carries from one update to the next are its own (Read_Radiation starts the field at zero).
 *
 * AN UPDATE IS THREE STEPS, declared at the end of this file for tools/test_radiation.c and for
 * any other solver that wants the same optics:
 *   1. Radiation_Layer_Optics     the opacity sources and the state -> the layer optics
 *   2. Radiation_Two_Stream       the layer optics alone -> direct beam, diffuse field, actinic flux
 *   3. Radiation_Photolysis_Rates the actinic flux -> the photolysis rate coefficients
 * THE SEAM IS THE LAYER OPTICS: step 2 sees nothing of the column but them. The opacity sources
 * of the working model are the entries of the absorber list; a new kind of source (the droplets
 * of cloud Scheme 1 in the snapshots v3.6 and v3.7) is one more addend in step 1, after the
 * list's entries, and never a new argument of step 2.
 *
 * Arrays are [level][wavelength], levels bottom to top; an interface array has NINTERF rows,
 * interface i being the bottom of level i. */

/* Layer optics: what the radiation scheme sees of one level at one wavelength. */
typedef struct
{
    double  dtau[NLEVEL][NWAVE13];  /* optical depth of the layer (absorption + scattering) */
    double  w0[NLEVEL][NWAVE13];    /* single-scattering albedo, capped at 1 - 1e-8; 0 where nothing
                                       absorbs or scatters */
    double  g0[NLEVEL][NWAVE13];    /* asymmetry factor: the scattering-weighted mean of the
                                       scatterers'; CONST_ag0 where nothing scatters */
} LayerOptics;

/* The absorber list ([radiation] cross_section_list, a build input) with its tables on the
 * wavelength grid. Entry k is an absorber for k < IRAYLEIGH and a scatterer (rayleigh/<SP> or
 * mie/<SP>) from there on; every entry is a species, whose number density enters. */
typedef struct
{
    int     species[NCRSAB];        /* combined species index of the entry (fixed species from NVAR) */
    double  cross[NCRSAB][NWAVE13]; /* cm2 per molecule or particle: the ABSORPTION cross section of
                                       an absorber entry, the SCATTERING cross section of a
                                       scatterer entry */
    double  asym[NCRSAB][NWAVE13];  /* asymmetry factor of a scatterer entry (CONST_ag0 for
                                       rayleigh/, the file's for mie/); not used for an absorber */
    double *cross_lev[NCRSAB];      /* an absorber entry whose species has a temperature set
                                       (docs/adr/0009): its absorption table per level,
                                       [level*NWAVE13 + wave], used in place of cross[k]; NULL for
                                       every other entry. One block may serve several entries. */
} AbsorberList;

/* What is photolysed: one row per photolysis of the network, in network order. */
typedef struct
{
    double  cross[NPHOTO][NWAVE13];     /* dissociation cross section of the reactant, cm2 */
    double  branch[NPHOTO][NWAVE13];    /* branching ratio of this photolysis */
    double *cross_lev[NPHOTO];          /* the dissociation table per level where the reactant has a
                                           temperature set, NULL otherwise (as AbsorberList.cross_lev) */
} PhotolysisTables;

/* The fluxes at the interfaces. diffuse_up and diffuse_down are the DIFFUSE FIELD: the
 * two-stream step iterates from the field it finds here, so they are state carried between
 * updates (zero for a cold start) as well as a result. direct_beam is a result only. */
typedef struct
{
    double  direct_beam[NINTERF][NWAVE13];  /* irradiance normal to the beam, W cm-2 nm-1 */
    double  diffuse_up[NINTERF][NWAVE13];   /* upward diffuse flux */
    double  diffuse_down[NINTERF][NWAVE13]; /* downward diffuse flux (zero at the top interface) */
} RadiationFluxes;

/* The radiation scheme of a run. Several MB: declare it static. */
typedef struct
{
    /* results a caller reads (the output files) */
    double   waves[NWAVE13];        /* the wavelength grid, nm (WAVE1..WAVE3 of Parameters.h) */
    double **actinic_flux;          /* [level][wave], photons s-1 cm-2 nm-1: for the full stellar
                                       flux at the beam angle, WITHOUT the diurnal factor; of the
                                       state of the last update */

    /* the rest belongs to the scheme */
    double   slant_angle;           /* zenith angle of the direct beam, degrees */
    double   diurnal_factor;        /* factor applied to every photolysis rate coefficient */
    double   bottom_albedo;         /* Lambertian albedo of the lower boundary */
    double   stel_flux[NWAVE13];    /* stellar flux on the grid, W cm-2 nm-1, normal to the beam */
    double   dz[NLEVEL];            /* layer thickness, cm */
    double   altitude[NLEVEL];      /* level and interface altitudes, cm: only written to the */
    double   alt_interf[NINTERF];   /*   optics dump */
    AbsorberList     absorbers;
    PhotolysisTables photolysis;
    LayerOptics      optics;        /* of the state of the last update */
    RadiationFluxes  fluxes;        /* the same, and the starting point of the next update */
    int      dumped;                /* the optics dump (SNAPE_OPTICS_DUMP) has been written */
} Radiation;

/* Read everything the radiation scheme needs and start its diffuse field at zero. It takes what
 * it reads and nothing more (not the run configuration), so that a test or a tool can build one
 * from a cross-section directory: the stellar-flux file, the absorber list and the cross-section
 * directory with its cross-section index; the beam angle (degrees, [0, 90)), the diurnal factor
 * and the bottom albedo; the species names (every entry of the list must be a species) and the
 * branch column of every photolysis, as Initialize read them from the network; the level
 * temperatures (the per-level tables of the temperature sets are built here once) and the
 * altitudes. The list's entry counts must be the compiled-in IRAYLEIGH and NCRSAB. Any missing
 * file, malformed row or count mismatch is fatal. */
void Read_Radiation(
        const char *stellar_flux,           /* [radiation] stellar_flux */
        const char *absorber_list,          /* [radiation] cross_section_list */
        const char *cross_section_dir,      /* [radiation] cross_section_dir */
        double  slant_angle,                /* [radiation] slant_angle */
        double  diurnal_factor,             /* [radiation] diurnal_factor */
        double  bottom_albedo,              /* [radiation] bottom_albedo */
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        const int    *branch_ind,           /* NPHOTO: 1-based branch column of every photolysis */
        const double *temperature,          /* NLEVEL, K */
        const double *altitude,             /* NLEVEL, level-centre altitudes, cm */
        const double *alt_interf,           /* NINTERF, interface altitudes, cm */
        Radiation *rad );

/* The photolysis rate coefficients of a state: the three steps in turn, written to the
 * photolysis positions of k_coef ([level*NREACT + NTWOBODY+NTHREEBODY + photolysis], every other
 * position untouched) and multiplied by the diurnal factor. conc_var is [level*NVAR + species],
 * conc_fix [level*NFIX + species]. The diffuse field is iterated to convergence within the call,
 * from the field the previous update left; returns the number of pairs of sweeps it took. With
 * the environment variable SNAPE_OPTICS_DUMP set to a file name, the first update of a Radiation
 * also writes its layer optics and fluxes there (the input of docs/figures/zhang2012/disort_column.c). */
int Radiation_Update( Radiation *rad, const double *conc_var, const double *conc_fix, double *k_coef );

/* Release what Read_Radiation allocated. */
void Free_Radiation( Radiation *rad );

/* ------------------------------------------------------------------------------------------------
 * The steps of an update. The model calls none of them directly; tools/test_radiation.c checks
 * each on planted inputs, without any input file.
 * ---------------------------------------------------------------------------------------------- */

/* The wavelength grid: NWAVE12 points from WAVE1 every BINRES12, then NWAVE23 points every
 * BINRES23 up to WAVE3. */
void Radiation_Wavelengths( double waves[NWAVE13] );

/* Step 1. The layer optics of a state: every entry of the absorber list adds its cross section
 * times its species' number density times the layer thickness dz (NLEVEL, cm) to the optical
 * depth, an absorber to the absorption and a scatterer to the scattering and, weighted with its
 * asymmetry factor, to the layer's asymmetry factor. */
void Radiation_Layer_Optics( const AbsorberList *ab, const double *dz,
                             const double *conc_var, const double *conc_fix, LayerOptics *lo );

/* Step 2. The two-stream solve on the layer optics alone: the direct beam by Beer's law along
 * the slant path, the diffuse field by repeated pairs of sweeps (down, then up) until no flux
 * changes by more than PHOTO_ITER_TOL of itself (at most PHOTO_ITER_MAX pairs, a warning on
 * stderr beyond), and the actinic flux at the levels (photons s-1 cm-2 nm-1). Boundaries: no
 * downward diffuse flux at the top; at the bottom a Lambertian surface of the given albedo
 * reflects the diffuse and the direct flux reaching it (0 = black). The iteration starts from
 * fl->diffuse_up and fl->diffuse_down as they are on entry. stel_flux and waves are NWAVE13
 * long. Returns the number of pairs of sweeps. */
int Radiation_Two_Stream( const LayerOptics *lo, const double *stel_flux, const double *waves,
                          double slant_angle, double bottom_albedo,
                          RadiationFluxes *fl, double **actinic_flux );

/* Step 3. The photolysis rate coefficients: for every level and photolysis the integral over
 * the wavelength grid (trapezoid on each of its two resolutions) of branching ratio times
 * dissociation cross section times actinic flux, times the diurnal factor, into the photolysis
 * positions of k_coef. */
void Radiation_Photolysis_Rates( double **actinic_flux, const PhotolysisTables *ph,
                                 double diurnal_factor, double *k_coef );

#endif /* SNAPE_RADIATION_H */
