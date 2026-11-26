/* The radiation scheme: the two-stream calculation that turns a state of the column into the
 * actinic flux at every level and wavelength and, from it, the photolysis rate coefficients.
 * headers/radiation.h says what the model calls and what the steps of an update are;
 * docs/adr/0016 why it is shaped like this.
 *
 * Since 2026-11-17. The readers were Initialize_Photo and Read_Temperature_Sets of initialize.c,
 * the calculation Update_RCOEF_Photo of update_rcoef.c, and main() held the tables, the
 * wavelength grid and the fluxes between them. The code was moved here unchanged in its
 * arithmetic: EVERY FLOATING-POINT SUM KEEPS ITS ORDER, so that the shipped output is reproduced
 * byte for byte. That is why the layer optical depth is summed entry by entry in step 1 beside
 * the absorption and scattering sums that give the single-scattering albedo, although the three
 * say the same thing: do not derive one from the others without regenerating output/.
 *
 * History of the calculation (the constants are in headers/Parameters.h and Constants.h): the
 * scheme is a translation of VULCAN-Venus's compute_flux. The beam geometry (the zenith angle of
 * the direct beam and the diurnal factor of the photolysis rates) is a run input since
 * 2026-10-28. Since 2026-10-29 the lower boundary of the diffuse field is Lambertian with the
 * albedo [radiation] bottom_albedo (0 = black, as before), and the two sweeps of the diffuse
 * field are repeated until it has converged within the call (PHOTO_ITER_* in Parameters.h).
 * With the environment variable SNAPE_OPTICS_DUMP set, the first update writes the optics it
 * used and its fluxes to that file, for the DISORT check of docs/figures/zhang2012/disort_column.c
 * (2026-10-29, docs/network-zhang2012-log.md). */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/utils.h"              /* LinSplInterp_FillValue, GetSpcIndex, allocate_matrix */
#include "headers/network_generated.h"  /* gen_photo_species */
#include "headers/radiation.h"
#include "headers/text_input.h"

#define RAD_PATH_MAX 4096   /* longest path handed in (CFG_PATH_MAX of headers/config.h) */

/* The wavelength grid: two resolutions, BINRES12 from WAVE1 to WAVE2 and BINRES23 from there to
 * WAVE3. Radiation_Photolysis_Rates integrates over exactly this grid. */
void Radiation_Wavelengths( double waves[NWAVE13] )
{
    int i;
    for ( i=0;i<NWAVE12;++i ) {
        waves[i]            = WAVE1 + i*BINRES12; }
    for ( i=0;i<NWAVE23;++i ) {
        waves[NWAVE12+i]    = WAVE2 + (i+1)*BINRES23; }
}

//==================================================================================================
//  The readers: stellar flux, cross sections, the absorber list, the temperature sets; everything
//  interpolated onto the wavelength grid.
//==================================================================================================

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// Temperature sets of the cross-section directory (docs/adr/0009, 2026-10-29).
//      The cross-section index <cross_section_dir>/temperatures.txt is REQUIRED: rows
//          <species> T1 T2 ...      (integer kelvin, strictly increasing, at least two;
//                                    '#' comment and blank lines ignored, a trailing '# ...' too)
//      name the species whose absorption and dissociation cross sections come as one table per
//      temperature, <species>/<species>_cross_<T>K.csv (the layout of <species>_cross.csv), in
//      place of the single <species>_cross.csv. The temperature profile is fixed, so the per-level
//      table of every absorber entry and every photolysis of such a species is built here once:
//      linear in temperature between the two bracketing tables, the nearest table unchanged below
//      the first and above the last (never extrapolated). A species absent from the index keeps its
//      single table (the per-level pointer stays NULL); a species of the index that is not in this
//      network's species list is reported and skipped, since the index describes the data, which
//      several networks share. Anything else (a missing index or table, a malformed row, a species
//      listed twice) is fatal. Branching ratios have no temperature set.
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#define NTEMP_MAX 16    /* temperatures per set */

/* One column of a comma-separated table of the cross-section directory: <SP>_cross*.csv (one
 * header line, then "wavelength, absorption, dissociation, ionisation": column 2 = absorption,
 * 3 = dissociation) or <SP>_branch.csv (two header lines, then "wavelength, branch 1, branch 2,
 * ..."). The wavelength, column 1, goes into wave_tmp and column `column` (counted from 1) into
 * cross_tmp. The nheader header lines are skipped whatever they hold; after them blank lines and
 * '#' comments are ignored and every row must hold a number in column 1 and in the wanted column
 * (the columns between are not looked at). Returns the number of rows, at least two and at most
 * dim_data. EVERY table of this layout is read here (since 2026-11-18, docs/adr/0018; until then
 * three of the four places had loops of their own, which crashed on a short row or a comment
 * line and read a non-number as zero). */
static int Read_Cross_Column( const char *path, int nheader, int column, double *wave_tmp, double *cross_tmp, int dim_data )
{
    FILE *fp = fopen(path, "r");
    char  buffer[1024];
    char *s, *tok;
    int   count = 0, lineno = 0, c;
    if ( fp == NULL ) { printf("\nFATAL: cannot open %s\n", path); exit(EXIT_FAILURE); }
    for ( c=0;c<nheader;++c ) {
        if ( Text_Get_Line(fp, buffer, sizeof(buffer), &lineno, path) == NULL ) { printf("\nFATAL: %s is empty\n", path); exit(EXIT_FAILURE); }
    }
    while ( (s = Text_Next_Line(fp, buffer, sizeof(buffer), &lineno, path)) != NULL ) {
        if ( count >= dim_data ) { printf("\nFATAL: %s has more than %d rows\n", path, dim_data); exit(EXIT_FAILURE); }
        tok = strtok(s, ",\n\r");
        if ( tok == NULL || !Text_Number(tok, &wave_tmp[count]) ) {
            printf("\nFATAL: %s line %d: the wavelength, column 1, is not a number\n", path, lineno);
            exit(EXIT_FAILURE);
        }
        for ( c=2;c<=column;++c ) {
            tok = strtok(NULL, ",\n\r");
            if ( tok == NULL ) { printf("\nFATAL: %s line %d: the row has fewer than %d columns\n", path, lineno, column); exit(EXIT_FAILURE); }
        }
        if ( !Text_Number(tok, &cross_tmp[count]) ) {
            printf("\nFATAL: %s line %d: column %d is not a number: '%s'\n", path, lineno, column, tok);
            exit(EXIT_FAILURE);
        }
        ++count;
    }
    fclose(fp);
    if ( count < 2 ) { printf("\nFATAL: %s: fewer than two data rows\n", path); exit(EXIT_FAILURE); }
    return count;
}

static void Read_Temperature_Sets(
        const char *cross_section_dir,
        const double *temperature,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        double  *waves,
        AbsorberList     *ab,       /* its species[] are read, its cross_lev[] set */
        PhotolysisTables *ph,       /* its cross_lev[] are set */
        double  *wave_tmp, double *cross_tmp, int dim_data
){
    char    path[RAD_PATH_MAX+64], path2[RAD_PATH_MAX+128], buffer[1024];
    FILE   *fp;
    int     i, j, k, m, line = 0, nsets = 0;
    int     listed[NSPEC];
    double *table;      /* NTEMP_MAX x NWAVE13: the tables of one species on the wavelength grid */

    for ( i=0;i<NCRSAB;++i ) { ab->cross_lev[i] = NULL; }
    for ( i=0;i<NPHOTO;++i ) { ph->cross_lev[i] = NULL; }
    for ( i=0;i<NSPEC;++i )  { listed[i] = 0; }

    snprintf(path, sizeof(path), "%s/temperatures.txt", cross_section_dir);
    fp = fopen(path, "r");
    if ( fp == NULL ) {
        printf("\nFATAL: cannot open the cross-section index %s (required in every cross-section directory, "
               "docs/adr/0009; a directory without temperature sets carries one that lists no species)\n", path);
        exit(EXIT_FAILURE);
    }
    table = (double*)malloc((size_t)NTEMP_MAX * NWAVE13 * sizeof(double));
    if ( table == NULL ) { printf("\nFATAL: out of memory for the temperature tables\n"); exit(EXIT_FAILURE); }
    printf("Cross-section index %s:\n", path);
    while ( fgets(buffer, sizeof(buffer), fp) ) {
        char *p = buffer, *tok;
        char  sp_nm[MLSPCNM];
        int   temps[NTEMP_MAX], ntemp = 0, isp, n_ph = 0, n_ab = 0, nlow = 0, nhigh = 0, column;
        line++;
        while ( *p == ' ' || *p == '\t' ) { p++; }
        if ( *p == '#' || *p == '\n' || *p == '\r' || *p == '\0' ) { continue; }
        tok = strtok(p, " \t\n\r");
        if ( strlen(tok) >= MLSPCNM ) { printf("\nFATAL: %s line %d: species name '%s' too long\n", path, line, tok); exit(EXIT_FAILURE); }
        strcpy(sp_nm, tok);
        while ( (tok = strtok(NULL, " \t\n\r")) != NULL ) {
            char *end;
            long  T;
            if ( *tok == '#' ) { break; }   /* trailing comment */
            T = strtol(tok, &end, 10);
            if ( *end != '\0' || T <= 0 ) {
                printf("\nFATAL: %s line %d: temperature '%s' is not a positive integer (kelvin)\n", path, line, tok);
                exit(EXIT_FAILURE);
            }
            if ( ntemp >= NTEMP_MAX ) { printf("\nFATAL: %s line %d: more than %d temperatures\n", path, line, NTEMP_MAX); exit(EXIT_FAILURE); }
            if ( ntemp > 0 && T <= temps[ntemp-1] ) {
                printf("\nFATAL: %s line %d: temperatures must increase (%d then %ld)\n", path, line, temps[ntemp-1], T);
                exit(EXIT_FAILURE);
            }
            temps[ntemp++] = (int)T;
        }
        if ( ntemp < 2 ) {
            printf("\nFATAL: %s line %d: '%s' needs at least two temperatures (a species with one table is "
                   "not listed; its table is <SP>_cross.csv)\n", path, line, sp_nm);
            exit(EXIT_FAILURE);
        }
        isp = GetSpcIndex(spc_var_names, spc_fix_names, sp_nm);
        if ( isp < 0 ) {
            printf("  %s (line %d): not a species of this network, its temperature set is not read\n", sp_nm, line);
            continue;
        }
        if ( listed[isp] ) { printf("\nFATAL: %s line %d: '%s' listed twice\n", path, line, sp_nm); exit(EXIT_FAILURE); }
        listed[isp] = 1;
        for ( i=0;i<NPHOTO;++i )    { if ( gen_photo_species[i] == isp ) { n_ph++; } }
        for ( j=0;j<IRAYLEIGH;++j ) { if ( ab->species[j] == isp )     { n_ab++; } }
        if ( n_ph + n_ab == 0 ) {
            printf("  %s (line %d): neither photolysed nor an absorber in this network, its temperature set is not read\n", sp_nm, line);
            continue;
        }
        for ( i=0;i<NLEVEL;++i ) {
            if ( temperature[i] < temps[0] )            { nlow++;  }
            else if ( temperature[i] > temps[ntemp-1] ) { nhigh++; }
        }
        for ( column=2;column<=3;++column ) {
            double *block;
            if ( column == 2 && n_ab == 0 ) { continue; }
            if ( column == 3 && n_ph == 0 ) { continue; }
            for ( m=0;m<ntemp;++m ) {
                int count;
                snprintf(path2, sizeof(path2), "%s/%s/%s_cross_%dK.csv", cross_section_dir, sp_nm, sp_nm, temps[m]);
                count = Read_Cross_Column(path2, 1, column, wave_tmp, cross_tmp, dim_data);
                printf("Reading %s, column %d (%d rows)\n", path2, column, count);
                LinSplInterp_FillValue( count, wave_tmp, cross_tmp, NWAVE13, waves, table + (size_t)m*NWAVE13,
                                        0.0, 0.0 /* zero outside the file's range, as for a single table */ );
            }
            block = (double*)malloc((size_t)NLEVEL * NWAVE13 * sizeof(double));
            if ( block == NULL ) { printf("\nFATAL: out of memory for the per-level tables of %s\n", sp_nm); exit(EXIT_FAILURE); }
            for ( i=0;i<NLEVEL;++i ) {
                const double T = temperature[i];
                double w;
                if ( T <= temps[0] )            { m = 0;       w = 0.0; }   /* the first table unchanged */
                else if ( T >= temps[ntemp-1] ) { m = ntemp-2; w = 1.0; }   /* the last table unchanged */
                else {
                    m = 0;
                    while ( T >= temps[m+1] ) { m++; }
                    w = ( T - temps[m] ) / (double)( temps[m+1] - temps[m] );
                }
                for ( k=0;k<NWAVE13;++k ) {
                    block[(size_t)i*NWAVE13+k] = (1.0-w) * table[(size_t)m*NWAVE13+k] + w * table[(size_t)(m+1)*NWAVE13+k];
                }
            }
            if ( column == 2 ) { for ( j=0;j<IRAYLEIGH;++j ) { if ( ab->species[j] == isp )     { ab->cross_lev[j] = block; } } }
            else               { for ( i=0;i<NPHOTO;++i )    { if ( gen_photo_species[i] == isp ) { ph->cross_lev[i] = block; } } }
        }
        printf("  %s: temperature set", sp_nm);
        for ( m=0;m<ntemp;++m ) { printf(" %d", temps[m]); }
        printf(" K for %d photolysis and %d absorber entries; levels below %d K: %d, above %d K: %d (the nearest table there)\n",
               n_ph, n_ab, temps[0], nlow, temps[ntemp-1], nhigh);
        nsets++;
    }
    fclose(fp);
    free(table);
    if ( nsets == 0 ) { printf("  no temperature sets: every table is the single <SP>_cross.csv\n"); }
}

void Read_Radiation(
        const char *stellar_flux,
        const char *absorber_list,
        const char *cross_section_dir,
        double  slant_angle,
        double  diurnal_factor,
        double  bottom_albedo,
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        const int    *branch_ind,
        const double *temperature,
        const double *altitude,
        const double *alt_interf,
        Radiation *rad
){
    AbsorberList     *ab = &rad->absorbers;
    PhotolysisTables *ph = &rad->photolysis;

    /* Everything starts at zero: the diffuse field (a cold start), the per-level table pointers,
     * the dump flag. */
    memset( rad, 0, sizeof(*rad) );
    rad->slant_angle    = slant_angle;
    rad->diurnal_factor = diurnal_factor;
    rad->bottom_albedo  = bottom_albedo;
    Radiation_Wavelengths( rad->waves );
    {
        int l;
        for ( l=0;l<NLEVEL;++l )  { rad->altitude[l]   = altitude[l]; }
        for ( l=0;l<NINTERF;++l ) { rad->alt_interf[l] = alt_interf[l]; }
        /* Layer thickness (upper interface altitude - lower interface altitude), cm */
        rad->dz[0] = alt_interf[1] - alt_interf[0]; /* No solid surface */
        for ( l=1;l<NLEVEL;++l )  { rad->dz[l] = alt_interf[l+1] - alt_interf[l]; }
    }
    rad->actinic_flux = allocate_matrix(NLEVEL, NWAVE13);
    if ( rad->actinic_flux == NULL ) { printf("\nFATAL: out of memory for the actinic flux\n"); exit(EXIT_FAILURE); }

    FILE    *fp_flux;   /* File storing stellar flux data */
    FILE    *fp_crs;    /* File storing branch and cross section data  */
    FILE    *fp_list;   /* File containing absorption cross section species list */

    int i, j;
    int IR_tmp;
    int count;
    char *pstr_tmp;
    char buffer[1024];
    char file_path1[RAD_PATH_MAX+64], file_path2[RAD_PATH_MAX+64];

    /* Set a very large size for temporary data storage */
    int dim_data = 10000;

    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /* PART I. Read stellar flux data */
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    
    double *arr_tmp1, *arr_tmp2;
    arr_tmp1 = (double*)malloc(dim_data * sizeof(double));
    arr_tmp2 = (double*)malloc(dim_data * sizeof(double));
    snprintf(file_path1, sizeof(file_path1), "%s", stellar_flux);
    fp_flux = fopen(file_path1, "r");
    if ( fp_flux == NULL ) { printf("\nFATAL: cannot open %s\n", file_path1); exit(EXIT_FAILURE); }
    /* Two columns, wavelength (nm) and flux (erg cm-2 s-1 nm-1); lines starting with '#' and
     * blank lines are ignored (since 2026-10-22; before, the first line was skipped blindly).
     * The file is the FULL stellar flux at the orbit, normal to the beam; the diurnal average is
     * the diurnal factor, applied to the photolysis rate coefficients in Radiation_Photolysis_Rates. */
    printf("Reading %s (wavelength, flux; '#' and blank lines ignored)\n", file_path1);
    count   = 0; /* Reset count as zero */
    {
        int line_no = 0;
        while ( fgets(buffer, sizeof(buffer), fp_flux) ) {
            char *p = buffer;
            ++line_no;
            while ( *p == ' ' || *p == '\t' ) ++p;
            if ( *p == '#' || *p == '\n' || *p == '\r' || *p == '\0' ) continue;
            if ( count >= dim_data ) {
                printf("\nFATAL: %s has more than %d data lines\n", file_path1, dim_data);
                exit(EXIT_FAILURE);
            }
            if ( sscanf(p, "%lf %lf", &arr_tmp1[count], &arr_tmp2[count]) != 2 ) {
                printf("\nFATAL: %s line %d: expected two numbers (wavelength, flux), got: %s\n",
                        file_path1, line_no, p);
                exit(EXIT_FAILURE);
            }
            ++count;
        }
        if ( count < 2 ) {
            printf("\nFATAL: %s holds fewer than two data lines\n", file_path1);
            exit(EXIT_FAILURE);
        }
    }
    //printf("\tdata's length is %d\n", count);
    fclose(fp_flux);
    printf("Stellar flux: dimension is %d, wave range is %e - %e\n",count,arr_tmp1[0], arr_tmp1[count-1]);
    // Interpolation. Interpolate to the wavelength grids set in the file "Parameters.h"
    if ( rad->waves[0] < arr_tmp1[0] || rad->waves[NWAVE13-1] > arr_tmp1[count-1] ) {
        printf("ERROR! ");
        printf("Required wavelength range is not fully covered by the provided stellar flux data!\n");
        //abort();
    }
    LinSplInterp_FillValue(
        count, arr_tmp1, arr_tmp2, 
        NWAVE13, rad->waves, rad->stel_flux,
        0.0, 0.0 /* Set value as zero if not in the arr_tmp1 range */
    );
    // Unit converted from ergs/s/cm2/nm to W/cm2/nm, and flux converted from stellar surface to 
    // planet orbital radius.
    for ( i=0;i<NWAVE13;++i ) {
        rad->stel_flux[i] *= 1.0e-7; // Unit conversion
        rad->stel_flux[i] *= pow(R_STEL/R_ORBIT, 2.0); // Convert to flux at planet orbital radius
    }
    printf("\tDebug: Stellar fluxes at %lf, %lf, and %lf nm are %e, %e, and %e, respectively\n", 
            rad->waves[0], rad->waves[1630], rad->waves[NWAVE13-1],
            rad->stel_flux[0], rad->stel_flux[1630], rad->stel_flux[NWAVE13-1]);
    free(arr_tmp1);
    free(arr_tmp2);

    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /* PART II. Read cross section data */
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    
    // Read files
    double *wave_tmp, *cross_tmp;
    //dim_data    = 10000;
    wave_tmp    = (double*)malloc(dim_data * sizeof(double));
    cross_tmp   = (double*)malloc(dim_data * sizeof(double));
    for ( i=0;i<NPHOTO;++i ) {
        IR_tmp  = gen_photo_species[i];   /* photolysed reactant */
        const char *sp_nm = ( IR_tmp < NVAR ) ? spc_var_names[IR_tmp] : spc_fix_names[IR_tmp-NVAR];
        snprintf(file_path1, sizeof(file_path1), "%s/%s/%s_branch.csv", cross_section_dir, sp_nm, sp_nm);
        snprintf(file_path2, sizeof(file_path2), "%s/%s/%s_cross.csv",  cross_section_dir, sp_nm, sp_nm);
        
        //==========================================================================================
        // Read the branch file
        //==========================================================================================
        /* two header lines; the branching ratio is column 1 + branch index (the wavelength is column 1) */
        printf("Reading %s, the %dth column\n", file_path1, branch_ind[i]);
        count = Read_Cross_Column( file_path1, 2, branch_ind[i]+1, wave_tmp, cross_tmp, dim_data );
        // Interpolation
        //printf("Debug Read_Radiation: %lf %lf %lf \n", cross_tmp[0], cross_tmp[99], cross_tmp[count-1]);
        LinSplInterp_FillValue(
            count, wave_tmp, cross_tmp, 
            NWAVE13, rad->waves, ph->branch[i],
            cross_tmp[0], cross_tmp[count-1] /* Set value as boundary value if not in the wave_tmp range */
        );
        //printf("Debug Read_Radiation: %lf %lf %lf \n", ph->branch[i][0], ph->branch[i][NWAVE12-1],
        //        ph->branch[i][NWAVE13-1]);
        
        //==========================================================================================
        // Read the PHOTOLYSIS cross section file
        //==========================================================================================
        /* one header line; column 3 is the photodissociation cross section (column 2 the absorption) */
        printf("Reading %s, the 2nd columns\n", file_path2);
        count = Read_Cross_Column( file_path2, 1, 3, wave_tmp, cross_tmp, dim_data );
        // Interpolation
        //printf("Debug Read_Radiation: %lf %lf %lf \n", cross_tmp[0], cross_tmp[99], cross_tmp[count-1]);
        LinSplInterp_FillValue(
            count, wave_tmp, cross_tmp, 
            NWAVE13, rad->waves, ph->cross[i],
            0.0, 0.0        /* Set value as zero if not in the wave_tmp range */
        );
        //printf("Debug Read_Radiation: %e %e %e \n", ph->cross[i][0], 
        //        ph->cross[i][NWAVE12-1], ph->cross[i][NWAVE13-1]);
    }
    
    //==============================================================================================
    // Read the ABSORPTION cross section file
    //==============================================================================================
    char crs_sp_name[64];   /* an entry of the absorber list: <SP>, rayleigh/<SP> or mie/<SP> */
    fp_list = fopen(absorber_list, "r"); /* Absorption cross section species list */
    if ( fp_list == NULL ) { printf("\nFATAL: cannot open %s\n", absorber_list); exit(EXIT_FAILURE); }
    /* The list is a BUILD input: tools/gen_snape_kernels.py compiles its entry counts in as
     * IRAYLEIGH (absorbers) and NCRSAB - IRAYLEIGH (the scatterers, which come last: "rayleigh/<SP>"
     * with the cross section of rayleigh/<SP>_scat.txt, and since 2026-10-28 "mie/<SP>" with the
     * scattering cross section and asymmetry factor of mie/<SP>_scat.txt). Count the file first and
     * refuse a mismatch, as the network reader does, so a configuration naming another list
     * cannot be read half-way. Every entry must be a species. The entries are separated by blanks
     * or line ends; a '#' starts a comment (since 2026-11-18, here and in the generator). */
    for ( i=0;i<NCRSAB;++i ) { for ( j=0;j<NWAVE13;++j ) ab->asym[i][j] = 0.0; }
    {
        int  n_abs = 0, n_ray = 0;
        char tok[64];
        while ( Text_Next_Token(fp_list, tok, sizeof(tok), NULL, absorber_list) ) {
            if ( strncmp(tok, "rayleigh/", 9) == 0 || strncmp(tok, "mie/", 4) == 0 ) {
                n_ray++;
            } else {
                if ( n_ray > 0 ) {
                    printf("\nFATAL: %s: absorber '%s' after a rayleigh/ or mie/ entry; the scatterers come last\n",
                           absorber_list, tok);
                    exit(EXIT_FAILURE);
                }
                n_abs++;
            }
        }
        if ( n_abs != IRAYLEIGH || n_ray != NCRSAB - IRAYLEIGH ) {
            printf("\nFATAL: %s lists %d absorbers and %d scatterers, but the binary was built for "
                   "IRAYLEIGH=%d and NCRSAB=%d (%d scatterers); run `make CONFIG=<this configuration>`\n",
                   absorber_list, n_abs, n_ray, IRAYLEIGH, NCRSAB, NCRSAB - IRAYLEIGH);
            exit(EXIT_FAILURE);
        }
        rewind(fp_list);
    }
    for ( i=0;i<IRAYLEIGH;++i ) {
        Text_Next_Token(fp_list, crs_sp_name, sizeof(crs_sp_name), NULL, absorber_list);
        ab->species[i] = GetSpcIndex(spc_var_names, spc_fix_names, crs_sp_name);
        if ( ab->species[i] < 0 ) {
            printf("\nFATAL: %s: absorber '%s' is not a species of the species list\n", absorber_list, crs_sp_name);
            exit(EXIT_FAILURE);
        }
        //printf("%s index is %d\n", crs_sp_name, ab->species[i]);
        snprintf(file_path1, sizeof(file_path1), "%s/%s/%s_cross.csv", cross_section_dir, crs_sp_name, crs_sp_name);
        /* one header line; column 2 is the absorption cross section */
        printf("Reading %s, the 1st column\n", file_path1);
        count = Read_Cross_Column( file_path1, 1, 2, wave_tmp, cross_tmp, dim_data );
        // Interpolation
        //printf("Debug Read_Radiation: %lf %lf %lf \n", cross_tmp[0], cross_tmp[99], cross_tmp[count-1]);
        LinSplInterp_FillValue(
            count, wave_tmp, cross_tmp, 
            NWAVE13, rad->waves, ab->cross[i],
            0.0, 0.0        /* Set value as zero if not in the wave_tmp range */
        );
        //printf("Debug Read_Radiation: %e %e %e \n", ab->cross[i][0], 
        //        ab->cross[i][NWAVE12-1], ab->cross[i][NWAVE13-1]);
    }
    
    //==============================================================================================
    // Scatterers: "rayleigh/<SP>" (rayleigh/<SP>_scat.txt: wavelength, cross section; asymmetry
    // factor CONST_ag0 = 0) and "mie/<SP>" (mie/<SP>_scat.txt: wavelength, scattering cross
    // section, asymmetry factor; 2026-10-28, the cloud optics of the Zhang et al. 2012 case, ADR
    // 0007 amended); whitespace-separated, '#' comment and blank lines skipped. In the shipped
    // lists the cloud modes V and V2 are mie/ scatterers and nothing else (since 2026-10-29; a
    // third mode, V3, since 2026-11-06, docs/adr/0013); the unknown UV absorber that the mode-1
    // particles carry is the fixed species Unknown_UV, an absorber above (since 2026-11-05,
    // docs/adr/0012; until then it was the absorber V).
    //==============================================================================================
    double *asym_tmp = (double*)malloc(dim_data * sizeof(double));
    for ( i=IRAYLEIGH;i<NCRSAB;++i ) {
        int is_mie;
        Text_Next_Token(fp_list, crs_sp_name, sizeof(crs_sp_name), NULL, absorber_list);
        is_mie = ( strncmp(crs_sp_name, "mie/", 4) == 0 );
        snprintf(file_path1, sizeof(file_path1), "%s/%s_scat.txt", cross_section_dir, crs_sp_name); /* File format is different than previous ones */
        pstr_tmp = strtok(crs_sp_name, "/");
        pstr_tmp = strtok(NULL, "/");
        ab->species[i] = GetSpcIndex(spc_var_names, spc_fix_names, pstr_tmp);
        if ( ab->species[i] < 0 ) {
            printf("\nFATAL: %s: scatterer '%s' is not a species of the species list\n", absorber_list, pstr_tmp);
            exit(EXIT_FAILURE);
        }
        fp_crs = fopen(file_path1, "r");
        if ( fp_crs == NULL ) { printf("\nFATAL: cannot open %s\n", file_path1); exit(EXIT_FAILURE); }
        printf("Reading %s, the 1st column\n", file_path1);
        count   = 0; /* Reset count as zero */
        {
            int   lineno = 0;
            char *p;
            /* comment and blank lines ignored; every cell read must be a number */
            while ( (p = Text_Next_Line(fp_crs, buffer, sizeof(buffer), &lineno, file_path1)) != NULL ) {
                if ( count >= dim_data ) { printf("\nFATAL: %s has more than %d rows\n", file_path1, dim_data); exit(EXIT_FAILURE); }
                pstr_tmp        = strtok(p, " \t\n\r");
                if ( !Text_Number(pstr_tmp, &wave_tmp[count]) ) { printf("\nFATAL: %s line %d: the wavelength is not a number\n", file_path1, lineno); exit(EXIT_FAILURE); }
                pstr_tmp = strtok(NULL, " \t\n\r");
                if ( pstr_tmp == NULL ) { printf("\nFATAL: %s: a line without a cross section\n", file_path1); exit(EXIT_FAILURE); }
                /* scattering cross section */
                if ( !Text_Number(pstr_tmp, &cross_tmp[count]) ) { printf("\nFATAL: %s line %d: the cross section is not a number: '%s'\n", file_path1, lineno, pstr_tmp); exit(EXIT_FAILURE); }
                if ( is_mie ) {
                    pstr_tmp = strtok(NULL, " \t\n\r");
                    if ( pstr_tmp == NULL ) { printf("\nFATAL: %s: a mie/ line needs a third column, the asymmetry factor\n", file_path1); exit(EXIT_FAILURE); }
                    if ( !Text_Number(pstr_tmp, &asym_tmp[count]) ) { printf("\nFATAL: %s line %d: the asymmetry factor is not a number: '%s'\n", file_path1, lineno, pstr_tmp); exit(EXIT_FAILURE); }
                    if ( !(asym_tmp[count] >= -1.0 && asym_tmp[count] <= 1.0) ) { printf("\nFATAL: %s: asymmetry factor %g outside [-1, 1]\n", file_path1, asym_tmp[count]); exit(EXIT_FAILURE); }
                } else {
                    asym_tmp[count] = CONST_ag0;
                }
                ++count;
            }
        }
        fclose(fp_crs);
        if ( count < 2 ) { printf("\nFATAL: %s: fewer than two data lines\n", file_path1); exit(EXIT_FAILURE); }
        // Interpolation (zero outside the file's range)
        LinSplInterp_FillValue(
            count, wave_tmp, cross_tmp, 
            NWAVE13, rad->waves, ab->cross[i],
            0.0, 0.0        /* Set value as zero if not in the wave_tmp range */
        );
        LinSplInterp_FillValue(
            count, wave_tmp, asym_tmp, 
            NWAVE13, rad->waves, ab->asym[i],
            CONST_ag0, CONST_ag0    /* where the file has no scattering the factor is immaterial */
        );
    }
    fclose(fp_list);

    /* The temperature sets of the directory (its index temperatures.txt): per-level tables for the
     * entries just read whose species has several tables (docs/adr/0009). */
    Read_Temperature_Sets( cross_section_dir, temperature, spc_var_names, spc_fix_names, rad->waves, ab, ph,
                           wave_tmp, cross_tmp, dim_data );

    free(wave_tmp);
    free(cross_tmp);
    free(asym_tmp);
}

void Free_Radiation( Radiation *rad )
{
    int i, j;
    /* the per-level cross-section tables of the temperature sets (one block may serve several
     * entries of the same species: free each block once) */
    for ( i=0;i<NCRSAB;++i ) {
        int seen = 0;
        for ( j=0;j<i;++j ) { if ( rad->absorbers.cross_lev[j] == rad->absorbers.cross_lev[i] ) { seen = 1; break; } }
        if ( !seen ) free(rad->absorbers.cross_lev[i]);
    }
    for ( i=0;i<NPHOTO;++i ) {
        int seen = 0;
        for ( j=0;j<i;++j ) { if ( rad->photolysis.cross_lev[j] == rad->photolysis.cross_lev[i] ) { seen = 1; break; } }
        if ( !seen ) free(rad->photolysis.cross_lev[i]);
    }
    for ( i=0;i<NCRSAB;++i ) { rad->absorbers.cross_lev[i]  = NULL; }
    for ( i=0;i<NPHOTO;++i ) { rad->photolysis.cross_lev[i] = NULL; }
    if ( rad->actinic_flux != NULL ) { free_matrix(rad->actinic_flux, NLEVEL, NWAVE13); rad->actinic_flux = NULL; }
}

//==================================================================================================
//  Step 1. The layer optics of a state, from the absorber list.
//  All of the calculation below is referred to the VULCAN model (Tsai et al. 2021; ...).
//==================================================================================================

void Radiation_Layer_Optics( const AbsorberList *ab, const double *dz,
                             const double *conc_var, const double *conc_fix, LayerOptics *lo )
{
    int i, j, k;
    int ind_tmp;
    double  total_scat, total_absorp, total_scat_g;

    /* Optical depth of every layer: every entry's cross section times its species' number density
     * times the layer thickness, summed in list order (absorbers, then scatterers). A NEW KIND OF
     * OPACITY SOURCE ADDS ITS EXTINCTION HERE, AFTER THE LIST'S ENTRIES, and its scattering,
     * absorption and asymmetry factor to the three sums of the second loop (docs/adr/0016). */
    for( i=NINTERF-2;i>-1;--i ){ // Vertical layer
        for( k=0;k<NWAVE13;++k ){
            lo->dtau[i][k] = 0.0;
        }
        for( j=0;j<NCRSAB;++j ){ // Absorption cross section species
            /* the entry's cross section at this level: its per-level table where the species has a
             * temperature set, the single table otherwise */
            const double *sig = ( ab->cross_lev[j] != NULL ) ? ab->cross_lev[j] + (size_t)i*NWAVE13 : ab->cross[j];
            ind_tmp = ab->species[j];
            // tau's unit check: cm2 * cm-3 * cm
            if( ind_tmp < NVAR ){
                for( k=0;k<NWAVE13;++k ){
                    lo->dtau[i][k]  += (sig[k] * conc_var[i*NVAR+ind_tmp] * dz[i]); 
                }
            } else {
                ind_tmp -= NVAR;
                for( k=0;k<NWAVE13;++k ){
                    lo->dtau[i][k]  += (sig[k] * conc_fix[i*NFIX+ind_tmp] * dz[i]);
                }
            }
        }
    }

    /* Single-scattering albedo w0 of every layer, from the SAME cross sections that build the
     * optical depth above: the absorption cross section (column 2 of <SP>_cross.csv) of every
     * absorber of the list and the Rayleigh cross section of every rayleigh/ entry, so that
     * dtau = (absorption + scattering) dz and w0 = scattering / (absorption + scattering) are
     * consistent. This is VULCAN-Venus's definition (op.py, compute_flux: tot_abs sums
     * var.cross[sp], the absorption column, over the photolysed species, which are the entries of
     * the absorber list; tot_scat sums cross_scat over scat_sp). Until 2026-10-19 the absorption
     * here was the photodissociation column (column 3) of the photolysed species, which made every
     * non-dissociating absorption (the 250-320 nm band of SO2, HOCl above 377 nm) act as
     * scattering in the diffuse field. In VULCAN-Venus the cloud modes V and V2 are absorbers:
     * their cross sections there are its fitted effective absorption of the two droplet modes
     * INCLUDING the unknown UV absorber, so those tables must not be moved to the scatterers (done
     * on 2026-10-19, reverted on 2026-10-22; docs/adr/0006, 0007). The shipped lists no longer use
     * those tables: the modes scatter (mie/V, mie/V2, since 2026-10-29; mie/V3 since 2026-11-06) and the unknown UV absorber
     * is the fixed species Unknown_UV, an absorber (2026-11-05, docs/adr/0012). Since 2026-10-28 a list may also hold
     * "mie/<SP>" scatterers (mie/<SP>_scat.txt: wavelength, scattering cross section, asymmetry
     * factor), which the Zhang et al. (2012) case uses for the paper's own cloud optics (ADR 0007
     * amended); their asymmetry factors enter the layer's g0 below. */
    for( i=0;i<NLEVEL;++i ){
        for( j=0;j<NWAVE13;++j ){
            total_scat      = 0.0;
            total_absorp    = 0.0;
            total_scat_g    = 0.0;
            for( k=0;k<NCRSAB;++k ){
                double  n_k;
                ind_tmp = ab->species[k];
                n_k     = ( ind_tmp < NVAR ) ? conc_var[i*NVAR+ind_tmp] : conc_fix[i*NFIX+ind_tmp-NVAR];
                if( k < IRAYLEIGH ){
                    total_absorp += ( ( ab->cross_lev[k] != NULL ) ? ab->cross_lev[k][(size_t)i*NWAVE13+j] : ab->cross[k][j] )*n_k;
                } else {
                    total_scat   += ab->cross[k][j]*n_k;
                    total_scat_g += ab->cross[k][j]*n_k*ab->asym[k][j];
                }
            }
            if( (total_absorp+total_scat) == 0.0 ) {
                lo->w0[i][j]    = 0.0;
            } else {
                lo->w0[i][j] = total_scat / (total_absorp+total_scat);
                // Avoid w0==1.0
                if( lo->w0[i][j] > (1.0-1.0e-8) ){ lo->w0[i][j] = 1.0-1.0e-8; }
            }
            lo->g0[i][j] = ( total_scat > 0.0 ) ? total_scat_g/total_scat : CONST_ag0;
        }
    }
}

//==================================================================================================
//  Step 2. The two-stream solve on the layer optics alone.
//==================================================================================================

int Radiation_Two_Stream( const LayerOptics *lo, const double *stel_flux, const double *waves,
                          double slant_angle, double bottom_albedo,
                          RadiationFluxes *fl, double **actinic_flux )
{
    int i, j;
    double  angle_cos;
    /* Work arrays, NINTERF x NWAVE13 each (about 5 MB together): on the heap, so that neither the
     * model nor the test needs an unlimited stack for them. */
    double (*work)[NWAVE13] = malloc( (size_t)6*NINTERF * sizeof(*work) );
    double (*tau)[NWAVE13]  = work;                 /* optical depth from the top of the model to the interface */
    double (*i_u)[NWAVE13]  = work + 1*NINTERF;
    double (*i_d)[NWAVE13]  = work + 2*NINTERF;
    double (*chi)[NWAVE13]  = work + 3*NINTERF;
    double (*xi)[NWAVE13]   = work + 4*NINTERF;
    double (*phi)[NWAVE13]  = work + 5*NINTERF;
    if ( work == NULL ) { printf("\nFATAL: Radiation_Two_Stream: out of memory\n"); exit(EXIT_FAILURE); }

    angle_cos = -1.0*cos(slant_angle*PI/180.0); // Convert to Matej's cosine defined in the outgoing hemisphere

    /* Optical depth above every interface: the layers above it, summed from the top down. */
    for( j=0;j<NWAVE13;++j ){
        tau[NINTERF-1][j] = 0.0;
    }
    for( i=NINTERF-2;i>-1;--i ){
        for( j=0;j<NWAVE13;++j ){
            tau[i][j] = lo->dtau[i][j] + tau[i+1][j];
        }
    }
    /* Top boundary: no downward diffuse flux. The sweeps never write this row. */
    for( j=0;j<NWAVE13;++j ){
        fl->diffuse_down[NINTERF-1][j] = 0.0;
    }

    double  tran, zeta_p, zeta_m, ll, g_p, g_m;
    double  val_1w0g0, val_1w0, val_prod, val_divide, val_denom;
    for( i=0;i<NINTERF;++i ){
        for( j=0;j<NWAVE13;++j ){
            // Beer's law for the intensity
            fl->direct_beam[i][j] = stel_flux[j]*exp(tau[i][j]/angle_cos);
        }
    }
    for( i=0;i<NLEVEL;++i ){
        for( j=0;j<NWAVE13;++j ){
            val_1w0g0   = 1.0 - lo->w0[i][j]*lo->g0[i][j];
            val_1w0     = 1.0 - lo->w0[i][j];
            val_prod    = val_1w0g0 * val_1w0;
            val_divide  = val_1w0 / val_1w0g0;
            tran = exp( -1.0/EDDCOEF * pow( val_prod, 0.5) * lo->dtau[i][j] );
            zeta_p = 0.5*( 1.0 + pow( val_divide, 0.5) );
            zeta_m = 0.5*( 1.0 - pow( val_divide, 0.5) );
            
            val_denom   = 1.0/(angle_cos*angle_cos) -1.0/(EDDCOEF*EDDCOEF)*val_prod;
            ll = ( val_prod - 1.0 ) / val_denom;
            // TBD: avoid zero denominator
            if( ll < -1.0e10 ){
                ll = -1.0e10;
            } else if ( ll > 1.0e10 ){
                ll = 1.0e10;
            }

            g_p = 0.5*( ll*(1.0/EDDCOEF+1.0/(angle_cos*val_1w0g0)) + 
                    lo->w0[i][j]*lo->g0[i][j]*angle_cos/val_1w0g0  );
            g_m = 0.5*( ll*(1.0/EDDCOEF-1.0/(angle_cos*val_1w0g0)) - 
                    lo->w0[i][j]*lo->g0[i][j]*angle_cos/val_1w0g0  );

            chi[i][j]   = zeta_m*zeta_m*tran*tran - zeta_p*zeta_p;
            xi[i][j]    = zeta_p*zeta_m*(1.0-tran*tran);
            phi[i][j]   = (zeta_m*zeta_m-zeta_p*zeta_p)*tran;

            i_u[i][j]   = phi[i][j]*g_p*(fl->direct_beam[i][j]*angle_cos*-1.0) - 
                (xi[i][j]*g_m+chi[i][j]*g_p)*(fl->direct_beam[i+1][j]*angle_cos*-1.0);
            i_d[i][j]   = phi[i][j]*g_m*(fl->direct_beam[i+1][j]*angle_cos*-1.0) - 
                (chi[i][j]*g_m+xi[i][j]*g_p)*(fl->direct_beam[i][j]*angle_cos*-1.0);

        }
    }
    /* The diffuse field. VULCAN's compute_flux makes one pair of sweeps per call: downward, every
     * layer's outgoing downward flux from the downward flux entering at its top and the upward
     * flux entering at its bottom (the previous iterate), then upward likewise. The top boundary
     * is no downward diffuse flux (fl->diffuse_down[NINTERF-1] is set to zero above and never
     * written by the sweeps; until 2026-11-17 it relied on the caller's zero); VULCAN's bottom
     * boundary is "zero upcoming flux", a black lower boundary. One
     * pair of sweeps is one Gauss-Seidel iteration of the coupled two-stream system, and until
     * 2026-10-29 SNAPE too made one per call, so that the field converged only over the repeated
     * calls of a run (100 per outer step early on) while the one-call rates diagnostic evaluated
     * an unconverged field (on the Zhang2012 scattering cloud 20-30 % low at 68 km, up to 4 times
     * low at 58 km). Since 2026-10-29 the pair is repeated within the call until no flux changes
     * by more than PHOTO_ITER_TOL of itself (at most PHOTO_ITER_MAX pairs, a warning on stderr
     * beyond; a flux below PHOTO_ITER_FLOOR of the stellar flux at its wavelength is measured
     * against that floor), each call starting from the field the arrays hold on entry (the
     * previous update's, or zero); and the
     * lower boundary is Lambertian with the albedo of [radiation] bottom_albedo: the upward
     * diffuse flux at the bottom interface is the albedo times the downward diffuse flux there
     * plus the direct beam's flux through the horizontal (cos(zenith angle) times its
     * irradiance). An albedo of 0 is the black boundary as before. */
    double  mu0 = -1.0*angle_cos;   /* cos(zenith angle) */
    double  change, fnew, den, dev;
    int     nsweep = 0;
    do {
        change = 0.0;
        nsweep++;
        // Propagating downward layer by layer
        for( i=NINTERF-2;i>-1;--i ){
            for( j=0;j<NWAVE13;++j ){
                fnew = 1.0/chi[i][j]*( phi[i][j]*fl->diffuse_down[i+1][j] - 
                        xi[i][j]*fl->diffuse_up[i][j] + i_d[i][j]/angle_cos );
                den = fmax( fabs(fnew), PHOTO_ITER_FLOOR*stel_flux[j] );
                if( den > 0.0 ){ dev = fabs(fnew - fl->diffuse_down[i][j])/den; if( dev > change ) change = dev; }
                fl->diffuse_down[i][j] = fnew;
            }
        }
        // Lower boundary: Lambertian reflection of the diffuse and the direct flux reaching it
        for( j=0;j<NWAVE13;++j ){
            fnew = bottom_albedo*( fl->diffuse_down[0][j] + mu0*fl->direct_beam[0][j] );
            den = fmax( fabs(fnew), PHOTO_ITER_FLOOR*stel_flux[j] );
            if( den > 0.0 ){ dev = fabs(fnew - fl->diffuse_up[0][j])/den; if( dev > change ) change = dev; }
            fl->diffuse_up[0][j] = fnew;
        }
        // Propagating upward layer by layer
        for( i=1;i<NINTERF;++i ){
            for( j=0;j<NWAVE13;++j ){
                fnew = 1.0/chi[i-1][j]*( phi[i-1][j]*fl->diffuse_up[i-1][j] - 
                        xi[i-1][j]*fl->diffuse_down[i][j] + i_u[i-1][j]/angle_cos );
                den = fmax( fabs(fnew), PHOTO_ITER_FLOOR*stel_flux[j] );
                if( den > 0.0 ){ dev = fabs(fnew - fl->diffuse_up[i][j])/den; if( dev > change ) change = dev; }
                fl->diffuse_up[i][j] = fnew;
            }
        }
    } while( change > PHOTO_ITER_TOL && nsweep < PHOTO_ITER_MAX );
    if( change > PHOTO_ITER_TOL ){
        fprintf(stderr, "WARNING: Radiation_Two_Stream: the diffuse field has not converged after %d pairs of "
                "sweeps (largest relative change %e, PHOTO_ITER_TOL %e)\n", nsweep, change, PHOTO_ITER_TOL);
    }

    // Calculate actinic flux
    double avg_direct_beam, total_flux;
    for( i=0;i<NLEVEL;++i ){
        for( j=0;j<NWAVE13;++j ){
            // The average flux from the direct beam
            // !!! WITHOUT multiplied by the cos zenith angle (flux per unit area 
            // perpendicular to the direction of propagation) !!!
            avg_direct_beam = 0.5*( fl->direct_beam[i][j] + fl->direct_beam[i+1][j]);
            // Devided by the Eddington coefficient to recover the total intensity (integrated 
            // over all directions)
            total_flux = avg_direct_beam + 0.5*( fl->diffuse_up[i][j] + fl->diffuse_up[i+1][j] + 
                    fl->diffuse_down[i+1][j] + fl->diffuse_down[i][j] )/EDDCOEF;
            // Actinic flux
            // TBD: check the difference between previous and current actinic fluxes and determine 
            // whether steady state is reached
            actinic_flux[i][j] = total_flux / CONST_hc * waves[j];  /* Using photons/s/cm2/nm as unit */
        }
    }

    free(work);
    return nsweep;
}

//==================================================================================================
//  The optics dump of the first update (SNAPE_OPTICS_DUMP).
//==================================================================================================

/* Diagnostic dump of the optics an update used (2026-10-29): with the environment variable
 * SNAPE_OPTICS_DUMP set to a file name, the FIRST update of a Radiation writes there the layer
 * optics (optical depth, single-scattering albedo and asymmetry factor of every layer and
 * wavelength), the per-entry scattering optical depths and asymmetry factors of the scatterer
 * entries, and the direct beam, the converged diffuse fluxes at the interfaces and the actinic
 * flux at the levels, so that another radiative-transfer solver
 * (docs/figures/zhang2012/disort_column.c, cdisort) can be run on the same column. Meant for the
 * rates diagnostic (one update); in a run only the first update, the initial state, is written.
 * THE LAYOUT IS READ BY THAT TOOL AND IS THE ONE OF 2026-10-29 (only the routine's name in the
 * first comment line changed on 2026-11-17): '#' comment lines, then
 * "NLEVEL NWAVE13 NSCAT slant_angle bottom_albedo EDDCOEF", the wavelengths (nm), the stellar
 * flux, the interface altitudes (cm, bottom to top), the level altitudes, then the blocks dtau,
 * w0, g0 (NLEVEL rows each, bottom to top, NWAVE13 values per row), per scatterer entry its
 * scattering optical depth and asymmetry factor (NLEVEL rows each), direct_beam, diffus_flux_up,
 * diffus_flux_down (NINTERF rows each) and actinic_flux (NLEVEL rows). The per-entry blocks are
 * why the dump is written by the update, which knows the absorber list, and not by step 2. */
static void Optics_Dump( Radiation *rad, const double *conc_var, const double *conc_fix, int nsweep )
{
    const AbsorberList    *ab = &rad->absorbers;
    const LayerOptics     *lo = &rad->optics;
    const RadiationFluxes *fl = &rad->fluxes;
    int i, j, ind_tmp;
    const char *dump_path = getenv("SNAPE_OPTICS_DUMP");
    if( dump_path != NULL && !rad->dumped ){
        FILE *fd = fopen(dump_path, "w");
        rad->dumped = 1;
        if( fd == NULL ){
            fprintf(stderr, "WARNING: Radiation_Update: cannot open SNAPE_OPTICS_DUMP file %s\n", dump_path);
        } else {
            int kk;
            fprintf(fd, "# SNAPE optics dump (Radiation_Update, first call): the per-layer optics of the two-stream scheme and its fluxes\n");
            fprintf(fd, "# NLEVEL NWAVE13 NSCAT slant_angle_deg bottom_albedo EDDCOEF\n");
            fprintf(fd, "%d %d %d %.10g %.10g %.10g\n", NLEVEL, NWAVE13, NCRSAB-IRAYLEIGH, rad->slant_angle, rad->bottom_albedo, (double)EDDCOEF);
            fprintf(fd, "# wavelengths (nm)\n");
            for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.10g", j ? "," : "", rad->waves[j]); } fprintf(fd, "\n");
            fprintf(fd, "# stellar flux (the stellar-flux file on the grid: energy flux normal to the beam, full Sun)\n");
            for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", rad->stel_flux[j]); } fprintf(fd, "\n");
            fprintf(fd, "# interface altitudes (cm), bottom to top, NINTERF values\n");
            for( i=0;i<NINTERF;++i ){ fprintf(fd, "%s%.7e", i ? "," : "", rad->alt_interf[i]); } fprintf(fd, "\n");
            fprintf(fd, "# level altitudes (cm), bottom to top, NLEVEL values\n");
            for( i=0;i<NLEVEL;++i ){ fprintf(fd, "%s%.7e", i ? "," : "", rad->altitude[i]); } fprintf(fd, "\n");
            fprintf(fd, "# dtau: layer optical depth (absorption + scattering), NLEVEL rows bottom to top, NWAVE13 values each\n");
            for( i=0;i<NLEVEL;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", lo->dtau[i][j]); } fprintf(fd, "\n"); }
            fprintf(fd, "# w0: layer single-scattering albedo (capped at 1 - 1e-8)\n");
            for( i=0;i<NLEVEL;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", lo->w0[i][j]); } fprintf(fd, "\n"); }
            fprintf(fd, "# g0: layer asymmetry factor (the scattering-weighted mean of the entries')\n");
            for( i=0;i<NLEVEL;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", lo->g0[i][j]); } fprintf(fd, "\n"); }
            for( kk=IRAYLEIGH;kk<NCRSAB;++kk ){
                fprintf(fd, "# scatterer entry %d of the list: scattering optical depth per layer (NLEVEL rows)\n", kk);
                for( i=0;i<NLEVEL;++i ){
                    ind_tmp = ab->species[kk];
                    double n_k = ( ind_tmp < NVAR ) ? conc_var[i*NVAR+ind_tmp] : conc_fix[i*NFIX+ind_tmp-NVAR];
                    for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", ab->cross[kk][j]*n_k*rad->dz[i]); }
                    fprintf(fd, "\n");
                }
                fprintf(fd, "# scatterer entry %d of the list: asymmetry factor (NLEVEL rows; CONST_ag0 for a rayleigh/ entry)\n", kk);
                for( i=0;i<NLEVEL;++i ){
                    for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", ab->asym[kk][j]); }
                    fprintf(fd, "\n");
                }
            }
            fprintf(fd, "# direct_beam: irradiance normal to the beam at the interfaces (NINTERF rows, bottom to top)\n");
            for( i=0;i<NINTERF;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", fl->direct_beam[i][j]); } fprintf(fd, "\n"); }
            fprintf(fd, "# diffus_flux_up: upward diffuse flux at the interfaces after %d pairs of sweeps\n", nsweep);
            for( i=0;i<NINTERF;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", fl->diffuse_up[i][j]); } fprintf(fd, "\n"); }
            fprintf(fd, "# diffus_flux_down: downward diffuse flux at the interfaces\n");
            for( i=0;i<NINTERF;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", fl->diffuse_down[i][j]); } fprintf(fd, "\n"); }
            fprintf(fd, "# actinic_flux: at the levels (photons s-1 cm-2 nm-1, full Sun), NLEVEL rows\n");
            for( i=0;i<NLEVEL;++i ){ for( j=0;j<NWAVE13;++j ){ fprintf(fd, "%s%.7e", j ? "," : "", rad->actinic_flux[i][j]); } fprintf(fd, "\n"); }
            fclose(fd);
            printf("\nRadiation_Update: optics dump written to %s\n", dump_path);
        }
    }
}

//==================================================================================================
//  Step 3. The photolysis rate coefficients from the actinic flux.
//==================================================================================================

void Radiation_Photolysis_Rates( double **actinic_flux, const PhotolysisTables *ph,
                                 double diurnal_factor, double *k_coef )
{
    int i, j, k;
    int istrt;
    double val_tmp1;

    // Calculate j_photo (or k coefficient ) for photochemical reactions
    //          j_photo = sum( branching ratio * dissociation cross section * actinic flux * dwave )
    // Unit check: photon-1 * cm2 * photons s-1 cm-2 nm-1 * nm = s-1
    // The trapezoid rule on the two resolutions of the grid: half an interval at both ends, half of
    // each interval at the point WAVE2 where they meet. The weights are written out as products in
    // this order on purpose (see the top of the file): a weight array would round differently.
    istrt = NTWOBODY+NTHREEBODY;    // Starting index for photochemical reactions
    for( i=0;i<NLEVEL;++i ){ // Altitude
        for( j=0;j<NPHOTO;++j ){ // Photolysis
            /* the dissociation cross section at this level: the per-level table where the species has a
             * temperature set, the single table otherwise */
            const double *sig_ph = ( ph->cross_lev[j] != NULL ) ? ph->cross_lev[j] + (size_t)i*NWAVE13 : ph->cross[j];
            val_tmp1 = ph->branch[j][0] * sig_ph[0] * actinic_flux[i][0] * 
                BINRES12 * 0.5;    // When wave index is 0
            for( k=1;k<NWAVE12-1;++k ){ // Wavelength
                val_tmp1 += ph->branch[j][k] * sig_ph[k] * actinic_flux[i][k] * BINRES12; 
            }
            val_tmp1 += ph->branch[j][NWAVE12-1] * sig_ph[NWAVE12-1] * 
                actinic_flux[i][NWAVE12-1] * (BINRES12+BINRES23) * 0.5; // When wave index is NWAVE12-1
            for( k=NWAVE12;k<NWAVE13-1;++k ){ // Wavelength
                val_tmp1 += ph->branch[j][k] * sig_ph[k] * actinic_flux[i][k] * BINRES23; 
            }
            val_tmp1 += ph->branch[j][NWAVE13-1] * sig_ph[NWAVE13-1] * 
                actinic_flux[i][NWAVE13-1] * BINRES23 * 0.5; // When wave index is NWAVE13-1
            
            // Store j_photo
            k_coef[i*NREACT+istrt+j] = val_tmp1 * diurnal_factor;
        }
    }
}

//==================================================================================================
//  The update: the three steps in turn.
//==================================================================================================

int Radiation_Update( Radiation *rad, const double *conc_var, const double *conc_fix, double *k_coef )
{
    int nsweep;

    Radiation_Layer_Optics( &rad->absorbers, rad->dz, conc_var, conc_fix, &rad->optics );
    nsweep = Radiation_Two_Stream( &rad->optics, rad->stel_flux, rad->waves,
                                   rad->slant_angle, rad->bottom_albedo,
                                   &rad->fluxes, rad->actinic_flux );
    Optics_Dump( rad, conc_var, conc_fix, nsweep );
    Radiation_Photolysis_Rates( rad->actinic_flux, &rad->photolysis, rad->diurnal_factor, k_coef );
    return nsweep;
}
