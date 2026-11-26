#!/usr/bin/env python3
"""Does tools/test_column.c notice when the column system is wrong?

Each entry of MUTANTS is one deliberate error in src/deriv_jacob.c (the set-up of the column
system, the refresh of its rate coefficients, the right-hand side, the Jacobian, the budget
terms) or in src/update_rcoef.c (the base rate coefficients and the special-reaction forms). For
every one the driver (tools/mutation.py) compiles the test against a copy of that file with the
single change and runs it, exactly as `make test` does; the test must fail. Nothing in the tree
is written.

    uv run --no-project python -I tools/mutate_column.py
    uv run --no-project python -I tools/mutate_column.py --only jac-below-thickness --keep

Written on 2026-11-18 with the column system (docs/adr/0019). Not part of `make test`. Keep the
list in step with the two sources: an entry whose text is no longer found exactly once is
reported.

Not in the list, because the shipped grid cannot show it and the planted one is built from it:
the distance between two level centres replaced by a layer thickness in the diffusion
coefficient (the two are equal on every grid whose interfaces lie half way between its levels).
"""
import os
import sys

sys.dont_write_bytecode = True                     # no tools/__pycache__ in the tree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mutation  # noqa: E402

D, U = "src/deriv_jacob.c", "src/update_rcoef.c"

MUTANTS = [
    # ---- the set-up
    dict(name="setup-sign", file=D, what="the diffusion coefficient with the wrong sign",
         old="col->Phi_coef[i] = -1.0*Kzz[i]*val_tmp/dzi[i];", new="col->Phi_coef[i] = 1.0*Kzz[i]*val_tmp/dzi[i];"),
    dict(name="setup-mean", file=D, what="M at an interface taken from the level above instead of the mean",
         old="val_tmp = 0.5 * (conc_fix[i*NFIX+INDSPCM] + conc_fix[(i-1)*NFIX+INDSPCM]);",
         new="val_tmp = conc_fix[i*NFIX+INDSPCM];"),
    dict(name="setup-kzz", file=D, what="Kzz of the interface below",
         old="col->Phi_coef[i] = -1.0*Kzz[i]*val_tmp/dzi[i];", new="col->Phi_coef[i] = -1.0*Kzz[i-1]*val_tmp/dzi[i];"),
    dict(name="setup-top", file=D, what="a diffusion coefficient at the top interface",
         old="    col->Phi_coef[NINTERF-1]     = 0.0;", new="    col->Phi_coef[NINTERF-1]     = col->Phi_coef[NINTERF-2];"),
    dict(name="setup-thickness", file=D, what="every layer gets the thickness of the layer above",
         old="        col->dz[i] = alt_interf[i+1] - alt_interf[i]; }",
         new="        col->dz[i] = alt_interf[(i+2 < NINTERF) ? i+2 : i+1] - alt_interf[(i+2 < NINTERF) ? i+1 : i]; }"),
    dict(name="setup-base-level", file=D, what="the base coefficients of every level at the bottom temperature",
         old="                        temperature[i],\n                        (col->k_base +i*NREACT)",
         new="                        temperature[0],\n                        (col->k_base +i*NREACT)"),
    dict(name="setup-kinf", file=D, what="the high-pressure exponents copied into the prefactors",
         old="col->Ainf_3B[i] = Ainf_3B[i];", new="col->Ainf_3B[i] = Binf_3B[i];"),
    dict(name="setup-fluxes", file=D, what="the bottom fluxes copied into the top fluxes",
         old="col->Phi_top[i] = Phi_top[i]; col->Phi_bottom[i] = Phi_bottom[i];",
         new="col->Phi_top[i] = Phi_bottom[i]; col->Phi_bottom[i] = Phi_bottom[i];"),
    dict(name="pattern-below", file=D, what="the pattern's entry for the level below addresses the level itself",
         old="            if( k>0 ) asub[c++] = (k-1)*NVAR + m;", new="            if( k>0 ) asub[c++] = k*NVAR + m;"),
    # ---- the refresh
    dict(name="refresh-copy", file=D, what="the base coefficients copied only the first time",
         old="           k_coef[i*NREACT+j] = k_coef_ini[i*NREACT+j];",
         new="           if ( k_coef[i*NREACT+j] == 0.0 ) k_coef[i*NREACT+j] = k_coef_ini[i*NREACT+j];"),
    dict(name="refresh-temperature", file=D, what="the special reactions of every level at the bottom temperature",
         old="                                col->temperature[i],\n", new="                                col->temperature[0],\n"),
    dict(name="refresh-state", file=D, what="the special reactions of every level read the bottom level's state",
         old="                                (y+i*NVAR), (col->conc_fix+i*NFIX),", new="                                (y), (col->conc_fix+i*NFIX),"),
    dict(name="refresh-fixed", file=D, what="the special reactions of every level read the bottom level's fixed species",
         old="                                (y+i*NVAR), (col->conc_fix+i*NFIX),", new="                                (y+i*NVAR), (col->conc_fix),"),
    dict(name="refresh-no-radiation", file=D, what="the photolysis coefficients are not refreshed",
         old="    return Radiation_Update( col->rad, y, col->conc_fix, k_coef );", new="    return 0;"),
    dict(name="refresh-three-body", file=D, what="only the two-body coefficients are copied afresh",
         old="       for( j=0;j<(NTWOBODY+NTHREEBODY);++j ){\n           k_coef[i*NREACT+j] = k_coef_ini[i*NREACT+j];",
         new="       for( j=0;j<(NTWOBODY+NTHREEBODY);++j ){\n           if ( j < NTWOBODY || k_coef[i*NREACT+j] == 0.0 ) k_coef[i*NREACT+j] = k_coef_ini[i*NREACT+j];"),
    # ---- the right-hand side
    dict(name="f-top-flux", file=D, what="the top boundary flux with the wrong sign",
         old="                Phi_p   = Phi_top[i];", new="                Phi_p   = -Phi_top[i];"),
    dict(name="f-bottom-flux", file=D, what="the bottom boundary flux ignored",
         old="                Phi_m   = Phi_bottom[i];", new="                Phi_m   = 0.0;"),
    dict(name="f-thickness", file=D, what="the flux divergence over the bottom layer's thickness",
         old="            ydot[k*NVAR + i] += (Phi_m - Phi_p) / dz[k];", new="            ydot[k*NVAR + i] += (Phi_m - Phi_p) / dz[0];"),
    dict(name="f-m-up", file=D, what="the mixing ratio of the level above taken with this level's M",
         old="        M_up        = (k==(NLEVEL-1)) ? conc_fix[k*NFIX+INDSPCM] : conc_fix[(k+1)*NFIX+INDSPCM];",
         new="        M_up        = conc_fix[k*NFIX+INDSPCM];"),
    dict(name="f-pin", file=D, what="the pinned species are not held",
         old="        ydot[ (ind_fix_bottom[i]) ] = 0.0;    }", new="        (void)ind_fix_bottom;    }"),
    dict(name="f-no-settling", file=D, what="the right-hand side without the settling",
         old="    Cloud_Settling_Rhs( cloud, y, ydot );\n", new="    (void)cloud;\n"),
    dict(name="f-no-cloud", file=D, what="the right-hand side without the cloud exchange",
         old="        Cloud_Rhs_Level( cloud, k, (y+k*NVAR), (ydot+k*NVAR) );\n", new=""),
    # ---- the Jacobian
    dict(name="jac-diagonal", file=D, what="the diffusion's diagonal entry with one coefficient of the wrong sign",
         old="                ( Phi_coef[k] + Phi_coef[k+1] ) / (M_middle*dz[k]);", new="                ( Phi_coef[k] - Phi_coef[k+1] ) / (M_middle*dz[k]);"),
    dict(name="jac-below-thickness", file=D, what="the entry of the level below divided by this level's thickness",
         old="                    ( -1.0*Phi_coef[k]/M_middle )/dz[k-1];", new="                    ( -1.0*Phi_coef[k]/M_middle )/dz[k];"),
    dict(name="jac-above-thickness", file=D, what="the entry of the level above divided by this level's thickness",
         old="                    ( Phi_coef[k+1]*-1.0/M_middle )/dz[k+1];", new="                    ( Phi_coef[k+1]*-1.0/M_middle )/dz[k];"),
    dict(name="jac-slot", file=D, what="the entry of the level above written into the slot of the level below",
         old="                J_data[ Jac_Slot_Below(xa, k+1, i) ] =", new="                J_data[ Jac_Slot_Above(xa, k+1, i) ] ="),
    dict(name="jac-no-settling", file=D, what="the Jacobian without the settling",
         old="    Cloud_Settling_Jac( cloud, y, J_data, xa );\n", new=""),
    dict(name="jac-no-cloud", file=D, what="the Jacobian without the cloud exchange",
         old="        Cloud_Jac_Level( cloud, k, (y+k*NVAR), Jlev );\n", new=""),
    dict(name="jac-pin", file=D, what="the rows of the pinned species are not zeroed",
         old="            J_data[m] = 0.0;\n", new="            (void)J_data;\n"),
    dict(name="jac-scatter", file=D, what="every row of a level gets the chemistry entries of the row after it",
         old="            memcpy( J_data + Jac_Slot_Chem(xa, k, m), Jlev + gen_xa_lev[m],",
         new="            memcpy( J_data + Jac_Slot_Chem(xa, k, m), Jlev + gen_xa_lev[m] + ( m+1 < NVAR && gen_xa_lev[m+2] - gen_xa_lev[m+1] >= gen_xa_lev[m+1] - gen_xa_lev[m] ? gen_xa_lev[m+1] - gen_xa_lev[m] : 0 ),"),
    # ---- the budget terms
    dict(name="budget-no-cloud", file=D, what="the budget's cloud term left at zero (it lands in the transport term)",
         old="        Cloud_Rhs_Level( cloud, k, (y+k*NVAR), (cloudt+k*NVAR) );\n", new=""),
    dict(name="budget-transport", file=D, what="the budget's transport term keeps the cloud term",
         old="transport[i] -= chem[i] + cloudt[i];", new="transport[i] -= chem[i];"),
    dict(name="budget-rates", file=D, what="the reaction rates of every level evaluated on the bottom level's state",
         old="gen_react_rates( (col->k_coef+k*NREACT), (y+k*NVAR), (col->conc_fix+k*NFIX), (rates+k*NREACT) );",
         new="gen_react_rates( (col->k_coef+k*NREACT), (y), (col->conc_fix+k*NFIX), (rates+k*NREACT) );"),
    # ---- the base coefficients and the special-reaction forms
    dict(name="base-sign", file=U, what="two-body Arrhenius with exp(+C/T)",
         old="rate_coefs[i] = A0_2B[i] * pow(temperature,B0_2B[i]) * exp(-1.0*C0_2B[i]/temperature);",
         new="rate_coefs[i] = A0_2B[i] * pow(temperature,B0_2B[i]) * exp(1.0*C0_2B[i]/temperature);"),
    dict(name="base-three-body", file=U, what="three-body k0 with the two-body exponent",
         old="rate_coefs[istrt+i] = A0_3B[i] * pow(temperature,B0_3B[i]) * exp(-1.0*C0_3B[i]/temperature);",
         new="rate_coefs[istrt+i] = A0_3B[i] * pow(temperature,B0_2B[i]) * exp(-1.0*C0_3B[i]/temperature);"),
    dict(name="special-order", file=U, what="the rows of the special reactions applied last to first",
         old="    for ( i=0;i<sp->n;++i ) {\n        t  = sp->target[i];", new="    for ( i=sp->n-1;i>=0;--i ) {\n        t  = sp->target[i];"),
    dict(name="lindemann", file=U, what="LINDEMANN without the third body's density",
         old="                k_coef[t] = kt*kinf / ( kt*tb + kinf );", new="                k_coef[t] = kt*kinf / ( kt + kinf );"),
    dict(name="lindemann-third-body", file=U, what="LINDEMANN always takes M as third body",
         old="                tb   = (isp < NVAR) ? conc_var[isp] : conc_fix[isp-NVAR];\n                k_coef[t] = kt*kinf / ( kt*tb + kinf );",
         new="                tb   = conc_M; (void)isp;\n                k_coef[t] = kt*kinf / ( kt*tb + kinf );"),
    dict(name="troe-exponent", file=U, what="TROE's exponent without the square",
         old="const double xpo = 1.0/(1.0 + lg*lg);", new="const double xpo = 1.0/(1.0 + lg);"),
    dict(name="troe-second-term", file=U, what="TROE's second term of Fc without its exponential",
         old="+ sp->c[i]*((sp->d[i] > 0.0) ? exp(-temperature/sp->d[i]) : 1.0);", new="+ sp->c[i];"),
    dict(name="reverse-eq", file=U, what="REVERSE_EQ inverted",
         old="k_coef[t] = k_coef[sp->ref[i]] / kt;", new="k_coef[t] = kt / k_coef[sp->ref[i]];"),
    dict(name="custom-cl2", file=U, what="CUSTOM_CL2 without the division by the temperature",
         old="k_coef[t] = sp->a[i] * ( sp->b[i]/temperature + conc_M ) * k_coef[sp->ref[i]];",
         new="k_coef[t] = sp->a[i] * ( sp->b[i] + conc_M ) * k_coef[sp->ref[i]];"),
    dict(name="prescale-m", file=U, what="PRESCALE_M multiplies where it should divide",
         old="k_coef[t] = kt / ( sp->a[i] + sp->b[i]*conc_M );", new="k_coef[t] = kt * ( sp->a[i] + sp->b[i]*conc_M );"),
    dict(name="co-oh-fc", file=U, what="CO_OH_JW06: the broadening factor without its third term",
         old="const double fc = 0.628*exp(-1223.0/T) + (1.0 - 0.628)*exp(-39.0/T) + exp(-T/255.0);",
         new="const double fc = 0.628*exp(-1223.0/T) + (1.0 - 0.628)*exp(-39.0/T);"),
    dict(name="co-oh-efficiency", file=U, what="CO_OH_JW06: the third-body efficiency ignored",
         old="const double k1a0   = sp->a[i]*tb", new="const double k1a0   = tb"),
    dict(name="het-free-molecular", file=U, what="HET_NUCLEATION: four times the free-molecular rate",
         old="k_coef[t] = alpha*PI*Rp*Rp*vbar;", new="k_coef[t] = 4.0*alpha*PI*Rp*Rp*vbar;"),
    dict(name="het-knudsen", file=U, what="HET_NUCLEATION: half the Knudsen number",
         old="const double Kn   = 2.0*Ds/(vbar*Rp);", new="const double Kn   = Ds/(vbar*Rp);"),
]

if __name__ == "__main__":
    mutation.run(__doc__, "test_column",
                 ["tools/test_column.c", D, U, "src/cloud.c", "src/radiation.c", "src/initialize.c",
                  "src/text_input.c", "src/config.c", "src/utils.c"],
                 MUTANTS, flags=["-O2", "-Wno-unused-result"], args=["config.ini"])
