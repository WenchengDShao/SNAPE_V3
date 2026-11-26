#!/usr/bin/env python3
"""Does tools/test_readers.c notice when a reader of the run inputs is wrong?

Each entry of MUTANTS is one deliberate error in src/text_input.c (the shared strict primitives),
src/initialize.c (the hash guard and the readers of the atmosphere, the state and the boundary
files) or src/radiation.c (the readers of the cross-section directory). For every one the driver
(tools/mutation.py) compiles the test against a copy of that file with the single change and runs
it, exactly as `make test` does; the test must fail. Nothing in the tree is written.

    uv run --no-project python -I tools/mutate_readers.py
    uv run --no-project python -I tools/mutate_readers.py --only state-more-rows --keep

Written on 2026-11-18 with the readers (docs/adr/0018). Not part of `make test`. Keep the list in
step with the three sources: an entry whose text is no longer found exactly once is reported.
"""
import os
import sys

sys.dont_write_bytecode = True                     # no tools/__pycache__ in the tree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mutation  # noqa: E402

T, I, R = "src/text_input.c", "src/initialize.c", "src/radiation.c"

MUTANTS = [
    # ---- the shared primitives
    dict(name="number-trailing", file=T, what="a number followed by text counts as a number",
         old="    if ( *end != '\\0' ) return 0;\n    if ( !isfinite(v) ) return 0;",
         new="    if ( !isfinite(v) ) return 0;"),
    dict(name="number-nan", file=T, what="nan and inf count as numbers",
         old="    if ( !isfinite(v) ) return 0;\n", new=""),
    dict(name="number-empty", file=T, what="an empty cell is the number zero",
         old="    if ( end == s ) return 0;\n    while ( *end==' '", new="    while ( *end==' '"),
    dict(name="line-comment", file=T, what="a line starting with '#' is not a comment",
         old="return ( *s=='\\0' || *s=='\\n' || *s=='\\r' || *s=='#' );",
         new="return ( *s=='\\0' || *s=='\\n' || *s=='\\r' );"),
    dict(name="line-long", file=T, what="a line longer than the buffer is read in pieces",
         old="    if ( strchr(buf, '\\n') == NULL && !feof(fp) ) {", new="    if ( 0 ) {"),
    dict(name="token-comment", file=T, what="a '#' does not end a token",
         old="if ( ch == ' ' || ch == '\\t' || ch == '\\r' || ch == '\\n' || ch == '#' ) { ungetc(ch, fp); break; }",
         new="if ( ch == ' ' || ch == '\\t' || ch == '\\r' || ch == '\\n' ) { ungetc(ch, fp); break; }"),
    dict(name="token-lineno", file=T, what="a comment line is not counted as a line",
         old="            if ( lineno != NULL ) (*lineno)++;\n            continue;\n        }\n        break;",
         new="            continue;\n        }\n        break;"),
    dict(name="rows-header", file=T, what="the header lines of a numeric table are read as rows",
         old="        if ( lineno <= nheader ) continue;\n", new=""),
    # ---- the hash guard
    dict(name="hash-order", file=I, what="the two files hashed in the other order",
         old="    h = fnv1a64_file(species_file, h);\n    h = fnv1a64_file(network_file, h);",
         new="    h = fnv1a64_file(network_file, h);\n    h = fnv1a64_file(species_file, h);"),
    dict(name="hash-off", file=I, what="a network other than the one built for is accepted",
         old="    if ( h != SNAPE_NETWORK_HASH ) {", new="    if ( 0 ) {"),
    # ---- the atmosphere
    dict(name="alt-increase", file=I, what="altitudes that do not increase are accepted",
         old="        if ( i != 0 && !(altitude[i] > altitude[i-1]) ) {", new="        if ( 0 ) {"),
    dict(name="alt-more", file=I, what="more altitudes than levels are accepted",
         old="    if ( Text_Next_Token(fp_atm, tok, sizeof(tok), NULL, altitude_file) ) {", new="    if ( 0 ) {"),
    dict(name="alt-interface", file=I, what="an interface at the level below instead of half way",
         old="if( i != 0 ) { alt_interf[i] = 0.5*(altitude[i]+altitude[i-1]); }",
         new="if( i != 0 ) { alt_interf[i] = altitude[i-1]; }"),
    dict(name="pressure-unit", file=I, what="the pressure left in dyn cm-2",
         old="            pressure[i] *= 1.0e-1; // Convert from dyne/cm2 to Pa\n", new=""),
    dict(name="profile-count", file=I, what="a profile with fewer rows than levels is accepted",
         old="        if ( n != NLEVEL ) {\n            printf(\"\\nFATAL: %s holds fewer than NLEVEL=%d rows of pressure",
         new="        if ( 0 ) {\n            printf(\"\\nFATAL: %s holds fewer than NLEVEL=%d rows of pressure"),
    dict(name="profile-columns", file=I, what="temperature and Kzz taken from each other's column",
         old="            temperature[i]  = rows[3*i+1];\n            Kzz_tmp[i]      = rows[3*i+2];",
         new="            temperature[i]  = rows[3*i+2];\n            Kzz_tmp[i]      = rows[3*i+1];"),
    dict(name="kzz-fill", file=I, what="Kzz zero at the two outer interfaces",
         old="        Kzz_tmp[0], Kzz_tmp[NLEVEL-1]   // Set value", new="        0.0, 0.0   // Set value"),
    # ---- the state
    dict(name="state-reset", file=I, what="the reset of the elapsed time ignored",
         old="        *time = 0.0;\n    } else {", new="    } else {"),
    dict(name="state-time", file=I, what="a word for the elapsed time read as zero",
         old="    if ( s == NULL || !Text_Number(s, time) ) {",
         new="    if ( s != NULL ) *time = atof(s);\n    if ( s == NULL ) {"),
    dict(name="state-fewer-rows", file=I, what="a state with fewer rows than levels is read (its last rows stay as they were)",
         old="        if ( s == NULL ) {\n            printf(\"\\nFATAL: %s holds %d rows of number densities",
         new="        if ( s == NULL ) break;\n        if ( 0 ) {\n            printf(\"\\nFATAL: %s holds %d rows of number densities"),
    dict(name="state-more-rows", file=I, what="rows after the last level are ignored",
         old="    if ( Text_Next_Line(fp_ini, buffer, nbuf, &lineno, path) != NULL ) {", new="    if ( 0 ) {"),
    dict(name="state-more-values", file=I, what="values after the last species of a row are ignored",
         old="        if ( strtok(NULL, \",\\r\\n\") != NULL ) {\n            printf(\"\\nFATAL: %s line %d: the row of level %d has more than",
         new="        if ( 0 ) {\n            printf(\"\\nFATAL: %s line %d: the row of level %d has more than"),
    dict(name="state-number", file=I, what="a word for a number density read as zero",
         old="            if ( !Text_Number(pstr_tmp, &v) ) {\n                printf(\"\\nFATAL: %s line %d: '%s' in the row of level",
         new="            v = atof(pstr_tmp);\n            if ( 0 ) {\n                printf(\"\\nFATAL: %s line %d: '%s' in the row of level"),
    dict(name="state-fixed-column", file=I, what="the fixed species' columns filled in reverse order",
         old="                conc_fix[i*NFIX+iq_tmp] = v;", new="                conc_fix[i*NFIX+(NFIX-1-iq_tmp)] = v;"),
    dict(name="state-altitude", file=I, what="a word for the altitude of a row is accepted",
         old="        if ( pstr_tmp == NULL || !Text_Number(pstr_tmp, &v) ) {", new="        if ( pstr_tmp == NULL ) {"),
    dict(name="state-header", file=I, what="a header that misses or repeats a species is accepted",
         old="        for( j=0;j<NSPEC;++j ){ if( seen[j] != 1 ){ nbad = 1; } }\n", new=""),
    # ---- the boundary files
    dict(name="bc-unknown", file=I, what="a species the list lacks is skipped (as before 2026-11-18)",
         old="            printf(\"\\nFATAL: %s line %d: '%s' is not a species of the species list (a row is a species and %s)\\n\",\n"
             "                   path, lineno, name, what);\n            exit(EXIT_FAILURE);\n        }\n        for ( i=0;i<n;++i ) {",
         new="            continue;\n        }\n        for ( i=0;i<n;++i ) {"),
    dict(name="bc-fixed", file=I, what="a fixed species is not told apart from a missing one",
         old="                if ( strcmp(spc_fix_names[i], name) == 0 ) {", new="                if ( 0 ) {"),
    dict(name="bc-twice", file=I, what="a species listed twice is accepted (the last value wins)",
         old="            if ( index[i] == isp ) {", new="            if ( 0 ) {"),
    dict(name="bc-value", file=I, what="a row without a number gets the value zero",
         old="        if ( !Text_Number(p, &value[n]) ) {", new="        value[n] = atof(p);\n        if ( 0 ) {"),
    dict(name="bc-comment", file=I, what="a comment after the value is not cut off",
         old="        if ( hash != NULL ) *hash = '\\0';\n", new=""),
    dict(name="bc-vmr-product", file=I, what="the pinned number density is the mixing ratio itself",
         old="value[i] * conc_fix[0*NFIX+INDSPCM]; // 0 suggests", new="value[i]; // 0 suggests"),
    dict(name="bc-vmr-count", file=I, what="a number of pinned species other than the build's is accepted",
         old="    if( n != NFIXBOTTOM ){", new="    if( 0 ){"),
    dict(name="bc-bottom-top", file=I, what="the bottom fluxes written into the top fluxes",
         old="        Phi_bottom[index[i]]    = value[i];", new="        Phi_top[index[i]]    = value[i];"),
    dict(name="bc-default", file=I, what="a species no file names gets a bottom flux of one",
         old="        Phi_bottom[i]   = 0.0;", new="        Phi_bottom[i]   = 1.0;"),
    # ---- the cross-section directory
    dict(name="xs-column", file=R, what="every table read one column to the left",
         old="        for ( c=2;c<=column;++c ) {", new="        for ( c=2;c<column;++c ) {"),
    dict(name="xs-header", file=R, what="the header lines of a table are read as rows",
         old="    for ( c=0;c<nheader;++c ) {\n        if ( Text_Get_Line(", new="    for ( c=0;c<0;++c ) {\n        if ( Text_Get_Line("),
    dict(name="xs-number", file=R, what="a word in a table read as zero",
         old="        if ( !Text_Number(tok, &cross_tmp[count]) ) {", new="        cross_tmp[count] = atof(tok);\n        if ( 0 ) {"),
    dict(name="xs-wavelength", file=R, what="a word for a wavelength read as zero",
         old="        if ( tok == NULL || !Text_Number(tok, &wave_tmp[count]) ) {",
         new="        if ( tok != NULL ) wave_tmp[count] = atof(tok);\n        if ( tok == NULL ) {"),
    dict(name="xs-rows", file=R, what="a table of one row is accepted",
         old="    if ( count < 2 ) { printf(\"\\nFATAL: %s: fewer than two data rows\\n\", path); exit(EXIT_FAILURE); }\n", new=""),
    dict(name="xs-max", file=R, what="more rows than the reader holds are written past its arrays",
         old="        if ( count >= dim_data ) { printf(\"\\nFATAL: %s has more than %d rows\\n\", path, dim_data); exit(EXIT_FAILURE); }\n", new=""),
    dict(name="branch-column", file=R, what="the branching ratio taken from the column before its own",
         old="count = Read_Cross_Column( file_path1, 2, branch_ind[i]+1, wave_tmp, cross_tmp, dim_data );",
         new="count = Read_Cross_Column( file_path1, 2, branch_ind[i], wave_tmp, cross_tmp, dim_data );"),
    dict(name="branch-header", file=R, what="one header line of the branching table instead of two",
         old="count = Read_Cross_Column( file_path1, 2, branch_ind[i]+1, wave_tmp, cross_tmp, dim_data );",
         new="count = Read_Cross_Column( file_path1, 1, branch_ind[i]+1, wave_tmp, cross_tmp, dim_data );"),
    dict(name="photo-column", file=R, what="the photolysis uses the absorption column",
         old="count = Read_Cross_Column( file_path2, 1, 3, wave_tmp, cross_tmp, dim_data );",
         new="count = Read_Cross_Column( file_path2, 1, 2, wave_tmp, cross_tmp, dim_data );"),
    dict(name="absorber-column", file=R, what="the absorbers use the dissociation column",
         old="count = Read_Cross_Column( file_path1, 1, 2, wave_tmp, cross_tmp, dim_data );",
         new="count = Read_Cross_Column( file_path1, 1, 3, wave_tmp, cross_tmp, dim_data );"),
    dict(name="scat-number", file=R, what="a word for a scattering cross section read as zero",
         old="                if ( !Text_Number(pstr_tmp, &cross_tmp[count]) ) {",
         new="                cross_tmp[count] = atof(pstr_tmp);\n                if ( 0 ) {"),
    dict(name="mie-range", file=R, what="an asymmetry factor outside [-1, 1] is accepted",
         old="                    if ( !(asym_tmp[count] >= -1.0 && asym_tmp[count] <= 1.0) ) {", new="                    if ( 0 ) {"),
    dict(name="mie-asym", file=R, what="the asymmetry factor of a mie/ entry is not read",
         old="                    if ( !Text_Number(pstr_tmp, &asym_tmp[count]) ) {",
         new="                    asym_tmp[count] = 0.7;\n                    if ( 0 ) {"),
    dict(name="list-order", file=R, what="an absorber after the scatterers is not told",
         old="                if ( n_ray > 0 ) {", new="                if ( 0 ) {"),
    dict(name="list-count", file=R, what="a list with other counts than the build's is read",
         old="        if ( n_abs != IRAYLEIGH || n_ray != NCRSAB - IRAYLEIGH ) {", new="        if ( 0 ) {"),
    dict(name="set-weight", file=R, what="the temperature set mixed half and half at every level",
         old="w = ( T - temps[m] ) / (double)( temps[m+1] - temps[m] );", new="w = 0.5;"),
    dict(name="set-twice", file=R, what="a species listed twice in the index is accepted",
         old="        if ( listed[isp] ) {", new="        if ( 0 ) {"),
    dict(name="stellar-unit", file=R, what="the stellar flux left in erg s-1",
         old="        rad->stel_flux[i] *= 1.0e-7; // Unit conversion\n", new=""),
]

if __name__ == "__main__":
    mutation.run(__doc__, "test_readers",
                 ["tools/test_readers.c", I, T, R, "src/config.c", "src/utils.c"],
                 MUTANTS, flags=["-O1", "-Wno-unused-result"], args=["config.ini"])
