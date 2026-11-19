/* R interface: R's values given to the C library (ectophys.h) and its results given back as R
 * values, through R's own C interface (.Call). Compiled with ectophys.cpp into one shared object
 * by r/R/ectophys.R (R CMD SHLIB); results come back in memory, no files written. Not part of the
 * command-line program.
 *
 * Each entry point makes a call, held by an R external pointer whose finalizer ends it: an R
 * error raised while R values are made (out of memory) then cannot leak the call. The values
 * are given without checking each one: the library keeps the first error of a call and does
 * nothing after it, so the calculation reports it. Errors of the model are raised as R errors,
 * "ectophys: <message>", after the call has ended. */

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ectophys.h"

static void finalize_call(SEXP holder)
{
    EctophysCall *call = (EctophysCall *)R_ExternalPtrAddr(holder);
    if (call)
    {
        ectophys_end(call);
        R_ClearExternalPtr(holder);
    }
}

/* a new call, held by holder (protected by the caller) */
static EctophysCall *begin_call(SEXP *holder)
{
    EctophysCall *call = ectophys_begin();
    *holder = PROTECT(R_MakeExternalPtr(call, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(*holder, finalize_call, TRUE);
    return call;
}

static void end_call(SEXP holder)
{
    finalize_call(holder);
}

/* ends the call and raises its error (or, when it has none, message); never returns (NORET, R's
 * [[noreturn]] or _Noreturn), as Rf_error does not */
NORET static void raise_error(SEXP holder, const char *message)
{
    EctophysCall *call = (EctophysCall *)R_ExternalPtrAddr(holder);
    char text[2048];
    const char *error = ectophys_error(call);
    snprintf(text, sizeof(text), "%s", error[0] ? error : message);
    end_call(holder);               /* frees the arena of the call */
    Rf_error("ectophys: %s", text); /* R's long jump: nothing of the call is left behind */
}

/* raises the call's error when a function of the library failed */
static void check(SEXP holder, int status)
{
    if (status != 0)
    {
        raise_error(holder, "");
    }
}

/* one string, the text of an argument */
static const char *text_argument(SEXP holder, SEXP value)
{
    if (!Rf_isString(value) || XLENGTH(value) != 1)
    {
        char message[128];
        snprintf(message, sizeof(message), "Expecting a single string value: [type=%s; extent=%lld].",
                 Rf_type2char(TYPEOF(value)), (long long)XLENGTH(value));
        raise_error(holder, message);
    }
    return CHAR(STRING_ELT(value, 0));
}

/* the element of an R list by its name (R_NilValue when absent) */
static SEXP list_element(SEXP list, const char *name)
{
    SEXP names = Rf_getAttrib(list, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(list); ++i)
    {
        if (names != R_NilValue && strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
        {
            return VECTOR_ELT(list, i);
        }
    }
    return R_NilValue;
}

/* ---- R's values given to the call ---- */

/* the parameters of R, a named character vector, every value as text: of the animal, or of a
 * stage of a life cycle */
static void give_parameters(SEXP holder, EctophysCall *call, SEXP parameters, const char *stage)
{
    SEXP names = Rf_getAttrib(parameters, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(parameters); ++i)
    {
        const char *key = names == R_NilValue ? "" : CHAR(STRING_ELT(names, i));
        const char *value = CHAR(STRING_ELT(parameters, i));
        if (stage)
        {
            ectophys_stage_parameter(call, stage, key, value);
        }
        else
        {
            ectophys_parameter(call, key, value);
        }
    }
}

/* the columns of an R list or data frame: numbers (and logical values), and the others as text
 * (refused by the model where it reads them, skipped elsewhere) */
static void give_environment(EctophysCall *call, SEXP columns)
{
    SEXP names = Rf_getAttrib(columns, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(columns); ++i)
    {
        SEXP column = VECTOR_ELT(columns, i);
        if (!Rf_isNumeric(column)) /* numbers and logical values (not factors) */
        {
            ectophys_environment_column(call, names == R_NilValue ? "" : CHAR(STRING_ELT(names, i)), NULL, 0);
            continue;
        }
        SEXP values = PROTECT(Rf_coerceVector(column, REALSXP)); /* (logical values as numbers) */
        ectophys_environment_column(call, names == R_NilValue ? "" : CHAR(STRING_ELT(names, i)), REAL(values),
                                    (uint64_t)XLENGTH(values));
        UNPROTECT(1);
    }
}

/* the microclimate as r/R/ectophys.R prepares it: a list of numbers, hourly vectors and hour x
 * node matrices (stored column after column, as the library reads them), or the path of a
 * microclimate folder */
static void give_microclimate(SEXP holder, EctophysCall *call, SEXP list)
{
    if (Rf_isString(list))
    {
        ectophys_microclimate_folder(call, CHAR(STRING_ELT(list, 0)));
        return;
    }
    SEXP names = Rf_getAttrib(list, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(list); ++i)
    {
        SEXP element = VECTOR_ELT(list, i);
        if (element == R_NilValue)
        {
            continue;
        }
        const char *name = names == R_NilValue ? "" : CHAR(STRING_ELT(names, i));
        if (!Rf_isNumeric(element) && !Rf_isLogical(element))
        {
            char message[160];
            snprintf(message, sizeof(message), "microclimate: %s must be numbers", name);
            raise_error(holder, message);
        }
        const int matrix = Rf_isMatrix(element);
        const uint64_t rows = matrix ? (uint64_t)Rf_nrows(element) : (uint64_t)XLENGTH(element);
        const uint64_t columns = matrix ? (uint64_t)Rf_ncols(element) : 1;
        SEXP values = PROTECT(Rf_coerceVector(element, REALSXP));
        ectophys_microclimate(call, name, REAL(values), rows, columns);
        UNPROTECT(1);
    }
}

/* numbers of an R value (NULL: none), for the length given in *count */
static const double *numbers_of(SEXP value, uint64_t *count)
{
    *count = value == R_NilValue ? 0 : (uint64_t)XLENGTH(value);
    return *count ? REAL(value) : NULL;
}

/* A life cycle of R: list(stages = <the parameters (as text) of embryo, larva, juvenile and
 * adult>, periods = <list of list(name, parameters, days and hours_of_day (text, "80-150, 200",
 * or NULL), hours (0/1 per hour of the environment, doubles, or NULL), stages = <names>)>). */
static void give_life_cycle(SEXP holder, EctophysCall *call, SEXP list)
{
    ectophys_life_cycle(call);
    SEXP stages = list_element(list, "stages"); /* named by stage (the model reads the names) */
    SEXP Stage_names = Rf_getAttrib(stages, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(stages); ++i)
    {
        give_parameters(holder, call, VECTOR_ELT(stages, i), CHAR(STRING_ELT(Stage_names, i)));
    }
    SEXP periods = list_element(list, "periods");
    for (R_xlen_t i = 0; i < XLENGTH(periods); ++i)
    {
        SEXP item = VECTOR_ELT(periods, i);
        uint64_t hour_count;
        const SEXP days = list_element(item, "days"), hours_of_day = list_element(item, "hours_of_day");
        const double *hours = numbers_of(list_element(item, "hours"), &hour_count);
        ectophys_period(call, text_argument(holder, list_element(item, "name")),
                        days == R_NilValue ? NULL : text_argument(holder, days),
                        hours_of_day == R_NilValue ? NULL : text_argument(holder, hours_of_day), hours, hour_count);
        SEXP parameters = list_element(item, "parameters");
        SEXP names = Rf_getAttrib(parameters, R_NamesSymbol);
        for (R_xlen_t k = 0; k < XLENGTH(parameters); ++k)
        {
            ectophys_period_parameter(call, CHAR(STRING_ELT(names, k)), CHAR(STRING_ELT(parameters, k)));
        }
        SEXP period_stages = list_element(item, "stages");
        for (R_xlen_t s = 0; s < XLENGTH(period_stages); ++s)
        {
            ectophys_period_stage(call, CHAR(STRING_ELT(period_stages, s)));
        }
    }
}

/* the inputs of a run: list(parameters, environment = <columns> or NULL, microclimate = <list,
 * or a folder's path> or NULL, life_cycle = <a life cycle> or NULL) */
static void give_run(SEXP holder, EctophysCall *call, SEXP run)
{
    if (list_element(run, "life_cycle") != R_NilValue)
    {
        give_life_cycle(holder, call, list_element(run, "life_cycle"));
    }
    else
    {
        give_parameters(holder, call, list_element(run, "parameters"), 0);
    }
    if (list_element(run, "microclimate") != R_NilValue)
    {
        give_microclimate(holder, call, list_element(run, "microclimate"));
    }
    else if (list_element(run, "environment") != R_NilValue)
    {
        give_environment(call, list_element(run, "environment"));
    }
}

/* ---- the results given back ---- */

/* a list of R values with their names (protected by the caller) */
static SEXP named_list(const char *const *names, const SEXP *values, int count)
{
    SEXP list = PROTECT(Rf_allocVector(VECSXP, count));
    SEXP list_names = PROTECT(Rf_allocVector(STRSXP, count));
    for (int i = 0; i < count; ++i)
    {
        SET_VECTOR_ELT(list, i, values[i]);
        SET_STRING_ELT(list_names, i, Rf_mkChar(names[i]));
    }
    Rf_setAttrib(list, R_NamesSymbol, list_names);
    UNPROTECT(2);
    return list;
}

/* the columns of the result, as a named list of numeric (or character) vectors */
static SEXP result_columns(const EctophysCall *call)
{
    const uint64_t columns = ectophys_result_columns(call), rows = ectophys_result_rows(call);
    SEXP list = PROTECT(Rf_allocVector(VECSXP, (R_xlen_t)columns));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)columns));
    for (uint64_t j = 0; j < columns; ++j)
    {
        SEXP values;
        if (ectophys_result_is_text(call, j))
        {
            values = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)rows));
            for (uint64_t i = 0; i < rows; ++i)
            {
                const char *text = ectophys_result_text(call, j, i);
                SET_STRING_ELT(values, (R_xlen_t)i, text ? Rf_mkChar(text) : NA_STRING);
            }
        }
        else
        {
            values = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)rows));
            ectophys_result_numbers(call, j, REAL(values));
            for (uint64_t i = 0; i < rows; ++i) /* missing: R's NA (the library's NaN) */
            {
                if (ISNAN(REAL(values)[i]))
                {
                    REAL(values)[i] = NA_REAL;
                }
            }
        }
        SET_VECTOR_ELT(list, (R_xlen_t)j, values);
        SET_STRING_ELT(names, (R_xlen_t)j, Rf_mkChar(ectophys_result_name(call, j)));
        UNPROTECT(1);
    }
    Rf_setAttrib(list, R_NamesSymbol, names);
    UNPROTECT(2);
    return list;
}

/* list(output = <list of columns>, info = <named character vector>) */
static SEXP result_list(const EctophysCall *call)
{
    SEXP output = PROTECT(result_columns(call));
    const uint64_t count = ectophys_result_info_count(call);
    SEXP info = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)count));
    SEXP info_names = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)count));
    for (uint64_t i = 0; i < count; ++i)
    {
        SET_STRING_ELT(info, (R_xlen_t)i, Rf_mkChar(ectophys_result_info_value(call, i)));
        SET_STRING_ELT(info_names, (R_xlen_t)i, Rf_mkChar(ectophys_result_info_name(call, i)));
    }
    Rf_setAttrib(info, R_NamesSymbol, info_names);
    const char *const names[] = {"output", "info"};
    const SEXP values[] = {output, info};
    SEXP list = named_list(names, values, 2);
    UNPROTECT(3);
    return list;
}

/* ---- the entry points ---- */

/* A run: run = list(parameters, environment, microclimate, life_cycle), as give_run(). */
SEXP r_ectophys_model_run(SEXP run)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_run(holder, call, run);
    check(holder, ectophys_run(call));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(2);
    return result;
}

/* the energy budget alone (run_deb): a run as give_run() takes it, its table the temperatures */
SEXP r_ectophys_model_run_deb(SEXP run)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_run(holder, call, run);
    check(holder, ectophys_run_deb(call));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(2);
    return result;
}

/* Many runs at once, on `threads` threads: runs is a list of runs as give_run() takes them; the
 * result is a list of the results, or of the error of each run that failed (a string). */
SEXP r_ectophys_model_runs(SEXP runs, SEXP threads)
{
    const R_xlen_t count = XLENGTH(runs);
    SEXP holders = PROTECT(Rf_allocVector(VECSXP, count));
    EctophysCall **calls = (EctophysCall **)R_alloc((size_t)count, sizeof(EctophysCall *));
    for (R_xlen_t i = 0; i < count; ++i)
    {
        SEXP holder;
        calls[i] = begin_call(&holder);
        SET_VECTOR_ELT(holders, i, holder);
        UNPROTECT(1);
        give_run(holder, calls[i], VECTOR_ELT(runs, i));
    }
    ectophys_run_calls(calls, (uint64_t)count, (uint64_t)Rf_asInteger(threads));
    SEXP results = PROTECT(Rf_allocVector(VECSXP, count));
    for (R_xlen_t i = 0; i < count; ++i)
    {
        const char *error = ectophys_error(calls[i]);
        SET_VECTOR_ELT(results, i, error[0] ? Rf_mkString(error) : result_list(calls[i]));
        end_call(VECTOR_ELT(holders, i));
    }
    UNPROTECT(2);
    return results;
}

/* the body geometry for each standard mass (g) */
SEXP r_ectophys_body_geometry(SEXP parameters, SEXP standard_masses_g)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    SEXP masses = PROTECT(Rf_coerceVector(standard_masses_g, REALSXP));
    check(holder, ectophys_body_geometry(call, REAL(masses), (uint64_t)XLENGTH(masses)));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(3);
    return result;
}

/* T_c from the measured skin temperature of every row of the environment */
SEXP r_ectophys_core_from_skin(SEXP parameters, SEXP environment)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_environment(call, environment);
    give_parameters(holder, call, parameters, 0);
    check(holder, ectophys_core_from_skin(call));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(2);
    return result;
}

/* the microclimate and its conditions (the parameters, as text) written to a folder that exists */
SEXP r_ectophys_write_microclimate_folder(SEXP parameters, SEXP microclimate, SEXP folder)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    give_microclimate(holder, call, microclimate);
    check(holder, ectophys_write_microclimate_folder(call, text_argument(holder, folder)));
    end_call(holder);
    UNPROTECT(1);
    return R_NilValue;
}

/* The environment table of the animal's usual place (its parameters) from a microclimate (a
 * list, or a folder's path): a named list of columns. */
SEXP r_ectophys_place_environment(SEXP parameters, SEXP microclimate)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    give_microclimate(holder, call, microclimate);
    check(holder, ectophys_place_environment(call));
    SEXP columns = PROTECT(result_columns(call));
    end_call(holder);
    UNPROTECT(2);
    return columns;
}

/* One decision of behaviour, at the moment `now` (a list of day_of_year, hour,
 * temperature_core_C, and optionally hydration, microhabitat, shade_percent,
 * water_depth_fraction, time_since_contact_s); returns list(steps = <the steps of the rules in
 * words>, options = <columns: every option predicted, with its step and chosen>, place = <the
 * place chosen, in words>). */
SEXP r_ectophys_explain_behaviour(SEXP parameters, SEXP microclimate, SEXP now)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    give_microclimate(holder, call, microclimate);
    /* the moment: a named character vector, every value by its name (unknown names refused) */
    SEXP names = Rf_getAttrib(now, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(now); ++i)
    {
        check(holder, ectophys_moment(call, CHAR(STRING_ELT(names, i)), CHAR(STRING_ELT(now, i))));
    }
    check(holder, ectophys_explain_behaviour(call));
    SEXP options = PROTECT(result_columns(call));
    const uint64_t step_count = ectophys_explanation_step_count(call);
    SEXP steps = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)step_count));
    for (uint64_t i = 0; i < step_count; ++i)
    {
        SET_STRING_ELT(steps, (R_xlen_t)i, Rf_mkChar(ectophys_explanation_step(call, i)));
    }
    SEXP place = PROTECT(Rf_mkString(ectophys_explanation_place(call)));
    const char *const result_names[] = {"steps", "options", "place"};
    const SEXP result_values[] = {steps, options, place};
    SEXP result = PROTECT(named_list(result_names, result_values, 3));
    end_call(holder);
    UNPROTECT(5);
    return result;
}

/* a period's hours file: list(hours), numbers */
SEXP r_ectophys_period_hours_file(SEXP path)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    check(holder, ectophys_period_hours_file(call, text_argument(holder, path)));
    SEXP columns = PROTECT(result_columns(call));
    end_call(holder);
    UNPROTECT(2);
    return columns;
}

/* names given to the constructor of a group, checked as every front end checks them */
SEXP r_ectophys_check_values(SEXP group, SEXP names, SEXP caller)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    const R_xlen_t count = XLENGTH(names);
    const char **texts = (const char **)R_alloc((size_t)count + 1, sizeof(const char *));
    for (R_xlen_t i = 0; i < count; ++i)
    {
        texts[i] = CHAR(STRING_ELT(names, i));
    }
    check(holder, ectophys_check_values(call, text_argument(holder, group), texts, (uint64_t)count,
                                        text_argument(holder, caller)));
    end_call(holder);
    UNPROTECT(1); /* the holder (begin_call) */
    return R_NilValue;
}

/* a file of "key = value" lines: list(key, value), texts */
SEXP r_ectophys_value_file(SEXP path)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    check(holder, ectophys_value_file(call, text_argument(holder, path)));
    SEXP columns = PROTECT(result_columns(call));
    end_call(holder);
    UNPROTECT(2);
    return columns;
}

/* a life cycle file: list(section, key, value, selection), texts */
SEXP r_ectophys_life_cycle_rows(SEXP path)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    check(holder, ectophys_life_cycle_rows(call, text_argument(holder, path)));
    SEXP columns = PROTECT(result_columns(call));
    end_call(holder);
    UNPROTECT(2);
    return columns;
}

/* every parameter with its group (animal_parameters, run_settings or environment_conditions), type,
 * topic, hourly, default and description, as a data frame of texts */
SEXP r_ectophys_parameter_table(void)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    check(holder, ectophys_parameter_table(call));
    SEXP table = PROTECT(result_columns(call));
    /* the automatic row names 1 to rows, in R's short form c(NA, -rows) */
    SEXP row_names = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(row_names)[0] = NA_INTEGER;
    INTEGER(row_names)[1] = -(int)ectophys_result_rows(call);
    Rf_setAttrib(table, R_ClassSymbol, Rf_mkString("data.frame"));
    Rf_setAttrib(table, R_RowNamesSymbol, row_names);
    end_call(holder);
    UNPROTECT(3);
    return table;
}
