
double** allocate_matrix(int nrow, int ncol);
int** allocate_matrix_int(int nrow, int ncol);

void free_matrix(double **matrix, int nrow, int ncol);
void free_matrix_int(int **matrix, int nrow, int ncol);

void LinSplInterp_FillValue(
        int n, double *x, double *y, int N, double *X, double *Y, 
        double FillValue1, double FillValue2
);

int GetSpcIndex(
        char    spc_var_names[NVAR][MLSPCNM],
        char    spc_fix_names[NFIX][MLSPCNM],
        char    *spnm
);

int CheckSteadyState(double *conc_old, double *conc_new, double *conc_fix, double dt, double tstart);

void Check_Negative(double *y, const double *abs_tol, int *n);   /* abs_tol: NLEVEL*NVAR */
void Check_Negative_Damp(double *y, double *y_next, int *n);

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
);

/* Per-level reaction rates and budget terms of a state (the `rates` diagnostic; see utils.c). */
void WriteRates_csv(
        const char *path,
        double  *altitude,
        const double *rates,
        const double *chem,
        const double *cloudt,
        const double *transport,
        char    spc_var_names[NVAR][MLSPCNM],
        char    react_names[NREACT][MLRCTNM],
        double  time
);

/* Reaction-formula lookup (see utils.c): whitespace and [ ] are ignored when matching. */
void CanonReact( char *dst, const char *src );
int  FindReactIndex( char react_names[NREACT][MLRCTNM], const char *formula );
