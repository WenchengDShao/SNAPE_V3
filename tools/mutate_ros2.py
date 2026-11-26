#!/usr/bin/env python3
"""Does tools/test_ros2.c notice when the integrator is wrong?

Each entry of MUTANTS is one deliberate error in src/ros2.c: in the ROS2 step (its constants, its
stages, its error estimate, the matrix it has factored) or in the step control (the error norm,
the next step size, what happens after a rejection, the step forced through below the minimum,
the last step of an interval, the hooks). For every one the driver (tools/mutation.py) compiles
the test against a copy of the file with the single change and runs it, exactly as `make test`
does; the test must fail. Nothing in the tree is written.

    uv run --no-project python -I tools/mutate_ros2.py
    uv run --no-project python -I tools/mutate_ros2.py --only no-growth --keep

Written on 2026-11-18 with the linear-solver seam (docs/adr/0020). Not part of `make test`. Keep
the list in step with src/ros2.c: an entry whose text is no longer found exactly once is reported.
The model's solver, src/solver_pardiso.c, is not in the list: the test does not link MKL, and what
checks that file is a run of the model.
"""
import os
import sys

sys.dont_write_bytecode = True                     # no tools/__pycache__ in the tree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mutation  # noqa: E402

R = "src/ros2.c"

MUTANTS = [
    # ---- the matrix
    dict(name="matrix-offdiagonal", file=R, what="the off-diagonal entries of the matrix with the Jacobian's sign",
         old="                ImJ_data[j] = - J_data[j];", new="                ImJ_data[j] = J_data[j];"),
    dict(name="matrix-diagonal", file=R, what="1/(gamma h) added to every entry of the matrix",
         old="            if (colIdx == rowIdx) {\n                ImJ_data[j] = GDTINV - J_data[j];", new="            if (1) {\n                ImJ_data[j] = GDTINV - J_data[j];"),
    dict(name="matrix-gamma", file=R, what="the matrix with 1/h for 1/(gamma h)",
         old="    double GDTINV       = 1.0 / (gamma*dt); // value of 1.0/(gamma*dt)\n    double *J_data      = solver->J;",
         new="    double GDTINV       = 1.0 / (dt); // value of 1.0/(gamma*dt)\n    double *J_data      = solver->J;"),
    dict(name="prepare-step", file=R, what="the analysis on the matrix of a step of 1 s",
         old="    ros2_matrix(solver, ROS2_ANALYSIS_DT);", new="    ros2_matrix(solver, 1.0);"),
    dict(name="prepare-code", file=R, what="the analysis' error code dropped",
         old="    return solver->analyse(solver);", new="    solver->analyse(solver);\n    return 0;"),
    dict(name="prepare-no-jacobian", file=R, what="the analysis on whatever the Jacobian array holds",
         old="    jac(t, y, solver->J, params);\n    ros2_matrix(solver, ROS2_ANALYSIS_DT);", new="    ros2_matrix(solver, ROS2_ANALYSIS_DT);"),
    # ---- the step
    dict(name="step-no-factor", file=R, what="a step solves with the factors of the step before",
         old="    if ( solver->factor(solver) ) {\n        abort();   }", new="    if ( solver->n < 0 && solver->factor(solver) ) {\n        abort();   }"),
    dict(name="step-factor-error", file=R, what="a failing factorisation is ignored",
         old="    if ( solver->factor(solver) ) {\n        abort();   }", new="    solver->factor(solver);"),
    dict(name="step-stage2-point", file=R, what="the second stage evaluated at the start state",
         old="        yp[i] = y[i] + k1[i]/gamma;", new="        yp[i] = y[i];"),
    dict(name="step-stage2-rhs", file=R, what="the second stage without the factor 2 of its first-stage term",
         old="        rhs[i] = ydot[i] - k1[i] * (2.0*GDTINV);", new="        rhs[i] = ydot[i] - k1[i] * (1.0*GDTINV);"),
    dict(name="step-weights", file=R, what="the result with the weights 1 and 1/2",
         old="        y_next[i] = y[i] + 1.5/gamma * k1[i] + 0.5/gamma * k2[i];", new="        y_next[i] = y[i] + 1.0/gamma * k1[i] + 0.5/gamma * k2[i];"),
    dict(name="step-error", file=R, what="the error estimate from the second stage alone",
         old="        error[i] = 0.5/gamma * k1[i] + 0.5/gamma * k2[i];", new="        error[i] = 0.5/gamma * k2[i];"),
    dict(name="step-gamma", file=R, what="gamma = 1.7 in a step",
         old="    const double gamma  = ROS2_GAMMA; // 1.0 + 1.0/sqrt(2.0)\n    double GDTINV       = 1.0 / (gamma*dt); // value of 1.0/(gamma*dt)\n    //double UROUND",
         new="    const double gamma  = 1.7; // 1.0 + 1.0/sqrt(2.0)\n    double GDTINV       = 1.0 / (gamma*dt); // value of 1.0/(gamma*dt)\n    //double UROUND"),
    dict(name="step-second-time", file=R, what="the second stage evaluated at the start time",
         old="    f(t + dt, yp, ydot, params);", new="    f(t, yp, ydot, params);"),
    # ---- the step control
    dict(name="norm-scale", file=R, what="the error norm weighted with the old state only",
         old="            double scale = abs_tol[i] + rel_tol * fmax(fabs(y[i]), fabs(y_next[i]));\n            err_norm += pow(error[i] / scale, 2);",
         new="            double scale = abs_tol[i] + rel_tol * fabs(y[i]);\n            err_norm += pow(error[i] / scale, 2);"),
    dict(name="norm-mean", file=R, what="the error norm not divided by the number of unknowns",
         old="        err_norm = sqrt(err_norm / n);", new="        err_norm = sqrt(err_norm);"),
    dict(name="factor-exponent", file=R, what="the step factor with the exponent 1/2",
         old="        fac     = 0.9 * pow(1.0 / err_norm, 1.0/3.0);", new="        fac     = 0.9 * pow(1.0 / err_norm, 1.0/2.0);"),
    dict(name="factor-limits", file=R, what="the step may grow twentyfold",
         old="        fac     = fmax(0.1, fmin(fac, 10.0));  /* Limit step size changes */", new="        fac     = fmax(0.1, fmin(fac, 20.0));  /* Limit step size changes */"),
    dict(name="accept-threshold", file=R, what="a step with an error norm up to 2 is accepted",
         old="        if ( (err_norm < 1.0) ) {", new="        if ( (err_norm < 2.0) ) {"),
    dict(name="step-max", file=R, what="the maximum step is not kept",
         old="            hnew = fmax(Hmin, fmin(hnew, Hmax));", new="            hnew = fmax(Hmin, hnew);"),
    dict(name="step-min", file=R, what="the minimum step is not kept after an accepted step",
         old="            hnew = fmax(Hmin, fmin(hnew, Hmax));", new="            hnew = fmin(hnew, Hmax);"),
    dict(name="no-growth", file=R, what="the step may grow right after a rejection",
         old="            if (RejectLastH) {  // No step size increase after a rejected step\n                hnew = fmin(hnew,h);\n            }", new=""),
    dict(name="third-rejection", file=R, what="no tenth from the third rejection in a row",
         old="            if (RejectMoreH) {\n                hnew = h*FacRej;\n            }", new=""),
    dict(name="second-rejection", file=R, what="a tenth already from the second rejection in a row",
         old="            RejectMoreH = RejectLastH;\n            RejectLastH = 1;", new="            RejectMoreH = 1;\n            RejectLastH = 1;"),
    dict(name="forced-off", file=R, what="a step below the minimum is rejected like any other",
         old="\t    if(h<Hmin) {", new="\t    if(0) {"),
    dict(name="forced-next", file=R, what="after a forced step the next one is the forced one's size",
         old="\t\th = Hmin;\n\t\tcontinue;", new="\t\tcontinue;"),
    dict(name="forced-time", file=R, what="a forced step does not advance the time",
         old="\t\t/* Force accept to prevent infinite loop at minimum step size */\n\t\tt += h;", new="\t\t/* Force accept to prevent infinite loop at minimum step size */"),
    dict(name="end-time", file=R, what="the last step is not cut to the end time",
         old="        if (t + h > t_end) {\n            h = t_end - t;\n        }", new=""),
    dict(name="result-time", file=R, what="the time reached is not handed back",
         old="        *t0 = t;", new="        (void)t0;"),
    # ---- the hooks
    dict(name="hook-accept", file=R, what="the accept hook is not called at an accepted step",
         old="            /* Accept step */\n            if ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);", new="            /* Accept step */"),
    dict(name="hook-accept-forced", file=R, what="the accept hook is not called at a forced step",
         old="\t\tif ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);\n", new=""),
    dict(name="hook-accept-late", file=R, what="the accept hook is called after its result became the state",
         old="            if ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);\n            t += h;\n            for (int i = 0; i < n; i++) {\n                y[i] = y_next[i];\n            }",
         new="            t += h;\n            for (int i = 0; i < n; i++) {\n                y[i] = y_next[i];\n            }\n            if ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);"),
    dict(name="hook-report", file=R, what="the report hook is handed the time before the step",
         old="            if ( hooks != NULL && hooks->report != NULL ) hooks->report(h, t, y, params);", new="            if ( hooks != NULL && hooks->report != NULL ) hooks->report(h, t - h, y, params);"),
    dict(name="hook-report-size", file=R, what="the report hook is handed the next step's size",
         old="            if ( hooks != NULL && hooks->report != NULL ) hooks->report(h, t, y, params);", new="            if ( hooks != NULL && hooks->report != NULL ) hooks->report(hnew, t, y, params);"),
]

if __name__ == "__main__":
    # the test takes a second; an error that makes the integrator run on for ever is stopped after a minute
    mutation.run(__doc__, "test_ros2", ["tools/test_ros2.c", R], MUTANTS, flags=["-O2"], timeout=60)
