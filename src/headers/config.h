#ifndef SNAPE_CONFIG_H
#define SNAPE_CONFIG_H

/* Run configuration (config.ini): every path the model opens and the elapsed-time switch.
 * Read once by Read_Config. Relative paths are resolved against the directory containing the
 * configuration file, so a case directory is self-contained and the model can be run from any
 * working directory (docs/adr/0003). config.c is the ONE reader of this file (since 2026-11-18):
 * the kernel generator asks tools/build_inputs, a helper built from config.c, for the five build
 * inputs, and has no parser and no key list of its own. */

#define CFG_PATH_MAX 4096

/* [cloud] scheme = none */
#define CLOUD_SCHEME_NONE (-1)

typedef struct
{
    char    file[CFG_PATH_MAX];               /* absolute path of the configuration file */
    char    dir[CFG_PATH_MAX];                /* its directory: base for relative paths */
    /* [network] */
    char    species_names[CFG_PATH_MAX];      /* build input (compiled into the kernels) */
    char    reactions[CFG_PATH_MAX];          /* build input */
    char    special_reactions[CFG_PATH_MAX];
    /* [atmosphere] */
    char    altitude[CFG_PATH_MAX];           /* level-centre altitudes, cm; build input (its
                                                 count = NLEVEL, docs/adr/0008) */
    char    profile[CFG_PATH_MAX];            /* pressure, temperature, Kzz per level */
    char    initial_state[CFG_PATH_MAX];      /* CSV in the model's own output layout */
    /* [boundary] */
    char    top_flux[CFG_PATH_MAX];
    char    bottom_flux[CFG_PATH_MAX];
    char    bottom_vmr[CFG_PATH_MAX];         /* build input (its variable species = NFIXBOTTOM) */
    /* [radiation] */
    char    stellar_flux[CFG_PATH_MAX];
    char    cross_section_list[CFG_PATH_MAX];
    char    cross_section_dir[CFG_PATH_MAX];  /* <SP>/<SP>_cross.csv, <SP>/<SP>_branch.csv,
                                                 rayleigh/<SP>_scat.txt */
    double  slant_angle;                      /* zenith angle of the direct beam, degrees,
                                                 0 <= angle < 90 (the single beam that stands for
                                                 the diurnally averaged calculation: 63 in the
                                                 shipped configuration since 2026-10-29, the
                                                 equinox mean cosine at 45 N, cos 63 = 2/pi cos 45;
                                                 58, VULCAN-Venus's sl_angle, until then; the
                                                 macro SLANGLE until 2026-10-28) */
    double  diurnal_factor;                   /* factor applied to every photolysis rate,
                                                 0 < factor <= 1 (0.5 = day-night average of
                                                 the full solar flux the stellar-flux file
                                                 holds; VULCAN's f_diurnal; the macro
                                                 F_DIURNAL until 2026-10-28) */
    double  bottom_albedo;                    /* Lambertian albedo of the lower boundary for
                                                 the diffuse field, 0 <= albedo <= 1 (0 = black,
                                                 the shipped value and VULCAN-Venus's; Zhang et
                                                 al. 2012 use 0.6 at their 58 km boundary;
                                                 a run input since 2026-10-29) */
    /* [output] */
    char    output_dir[CFG_PATH_MAX];         /* created if missing */
    /* [run] */
    int     reset_time_elapsed;               /* 1: start at t = 0; 0: resume from the time
                                                 written in initial_state */
    /* [cloud] */
    int     cloud_scheme;                     /* CLOUD_SCHEME_NONE, 0 for Scheme 0 or 1 for
                                                 Scheme 1 (see cloud.h, docs/adr/0004, 0005) */
    char    svp[CFG_PATH_MAX];                /* saturation vapour pressure curves, one row per
                                                 condensible species (run input, always read) */
    double  cloud_rate;                       /* relaxation rate kc, s-1 (> 0): Scheme 0's rate,
                                                 used by every pair handled by Scheme 0, i.e. all
                                                 pairs under scheme = 0 and the relaxation
                                                 species under scheme = 1 (not used under
                                                 scheme = none: no cloud exchange at all) */
    char    relaxation_species[CFG_PATH_MAX]; /* the condensible species whose pairs use Scheme 0
                                                 (the relaxation term) under scheme 0 or 1; NOT
                                                 USED under scheme = none, where nothing is
                                                 exchanged (the user's decision of 2026-11-13,
                                                 docs/adr/0010 amended), though still checked:
                                                 species names separated by commas or blanks, or
                                                 'none' (since 2026-11-01, docs/adr/0010); kept
                                                 verbatim here, parsed and checked against the
                                                 network's pairs by Read_Cloud */
    char    ccn[CFG_PATH_MAX];                /* Scheme 1: cloud condensation nuclei profile,
                                                 "altitude[km] number_density[cm-3]" rows
                                                 (always required, read only by Scheme 1) */
    char    solution_dir[CFG_PATH_MAX];       /* Scheme 1: directory of the H2SO4-H2O solution
                                                 tables (Zeleznik 1991; 200K.txt, 250K.txt,
                                                 298K.txt, 350K.txt in the OASIS layout) */
} RunConfig;

/* Read the configuration at path: Parse_Config, then Check_Config_Files. Any syntax, schema or
 * existence problem is fatal with the file name and line number. */
void Read_Config( const char *path, RunConfig *cfg );

/* The first half: the file's syntax, its keys (every key of the schema once, no other) and
 * their values, with every path resolved to an absolute one. It opens the configuration file
 * and nothing else, and creates nothing. The cloud scheme value must be 'none', '0' or '1'; the
 * relaxation rate a positive number; the relaxation species a non-empty text (its entries are
 * checked by Read_Cloud); the slant angle a number of degrees in [0, 90); the diurnal factor a
 * number in (0, 1]; the bottom albedo a number in [0, 1]. This is what the build asks
 * (tools/build_inputs): a configuration it accepts is one the binary will accept, up to the
 * files being there. */
void Parse_Config( const char *path, RunConfig *cfg );

/* The second half, for the configuration Parse_Config has just read: every input file must
 * open, cross_section_dir and solution_dir must be directories, output_dir is created. */
void Check_Config_Files( const RunConfig *cfg );

/* Print every key with its resolved value as one block on stdout. */
void Print_Config( const RunConfig *cfg );

#endif /* SNAPE_CONFIG_H */
