/* R interface: R's values given to the C library (ectophys.h) and its results given back as R
 * values, through R's own C interface (.Call). Compiled with ectophys.cpp into one shared object
 * by r/R/ectophys.R (R CMD SHLIB); results come back in memory, no files written. Not part of the
 * command-line program.
 *
 * Each entry point makes a call, held by an R external pointer whose finalizer ends it: an R
 * error raised while R values are made (out of memory) then cannot leak the call. Errors of
 * the model are raised as R errors, "ectophys: <message>", after the call has ended. */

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
    const char *error = call ? ectophys_error(call) : "";
    snprintf(text, sizeof(text), "%s", error[0] ? error : message);
    end_call(holder);               /* frees the arena of the call */
    Rf_error("ectophys: %s", text); /* R's long jump: nothing of the call is left behind */
}

/* raises the call's error when a function of the library failed */
static void check(SEXP holder, int status)
{
    if (status != 0)
        raise_error(holder, "");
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
        if (names != R_NilValue && strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
            return VECTOR_ELT(list, i);
    return R_NilValue;
}

/* ---- R's values given to the call ---- */

/* the parameters of R, a named character vector, every value as text: of the animal, or of a
 * stage of a life cycle */
static void give_parameters(SEXP holder, EctophysCall *call, SEXP parameters, const char *stage)
{
    if (!Rf_isString(parameters))
        raise_error(holder, "the parameters must be texts");
    SEXP names = Rf_getAttrib(parameters, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(parameters); ++i)
    {
        const char *key = names == R_NilValue ? "" : CHAR(STRING_ELT(names, i));
        const char *value = CHAR(STRING_ELT(parameters, i));
        check(holder, stage ? ectophys_stage_parameter(call, stage, key, value) : ectophys_parameter(call, key, value));
    }
}

/* the known numeric (and logical) columns of an R list or data frame; dates, text and other
 * columns are skipped */
static void give_environment(SEXP holder, EctophysCall *call, SEXP columns)
{
    SEXP names = Rf_getAttrib(columns, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(columns); ++i)
    {
        SEXP column = VECTOR_ELT(columns, i);
        if (!Rf_isNumeric(column) && !Rf_isLogical(column))
            continue;
        SEXP values = PROTECT(Rf_coerceVector(column, REALSXP)); /* (logical values as numbers) */
        const int status = ectophys_environment_column(call, names == R_NilValue ? "" : CHAR(STRING_ELT(names, i)),
                                                       REAL(values), (uint64_t)XLENGTH(values));
        UNPROTECT(1);
        check(holder, status);
    }
}

/* the microclimate as r/R/ectophys.R prepares it: a list of numbers, hourly vectors and hour x
 * node matrices (stored column after column, as the library reads them) */
static void give_microclimate(SEXP holder, EctophysCall *call, SEXP list)
{
    SEXP names = Rf_getAttrib(list, R_NamesSymbol);
    for (R_xlen_t i = 0; i < XLENGTH(list); ++i)
    {
        SEXP element = VECTOR_ELT(list, i);
        if (element == R_NilValue)
            continue;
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
        const int status = ectophys_microclimate(call, name, REAL(values), rows, columns);
        UNPROTECT(1);
        check(holder, status);
    }
}

/* the names of the stages, in the order of a life cycle's list (animal/life_cycle.h) */
static const char *const stage_names[] = {"embryo", "larva", "juvenile", "adult"};

/* A life cycle of R: list(stages = <the parameters (as text) of embryo, larva, juvenile and
 * adult>, periods = <list of list(name, parameters, hours = <0/1 per hour>, stages = <names>)>). */
static void give_life_cycle(SEXP holder, EctophysCall *call, SEXP list)
{
    check(holder, ectophys_life_cycle(call));
    SEXP stages = list_element(list, "stages");
    if (XLENGTH(stages) != 4)
        raise_error(holder, "a life cycle has the parameters of the four stages");
    for (int i = 0; i < 4; ++i)
        give_parameters(holder, call, VECTOR_ELT(stages, i), stage_names[i]);
    SEXP periods = list_element(list, "periods");
    for (R_xlen_t i = 0; i < XLENGTH(periods); ++i)
    {
        SEXP item = VECTOR_ELT(periods, i);
        SEXP hours = PROTECT(Rf_coerceVector(list_element(item, "hours"), REALSXP));
        const int status = ectophys_period(call, text_argument(holder, list_element(item, "name")), REAL(hours),
                                           (uint64_t)XLENGTH(hours));
        UNPROTECT(1);
        check(holder, status);
        SEXP parameters = list_element(item, "parameters");
        SEXP names = Rf_getAttrib(parameters, R_NamesSymbol);
        for (R_xlen_t k = 0; k < XLENGTH(parameters); ++k)
            check(holder, ectophys_period_parameter(call, CHAR(STRING_ELT(names, k)), CHAR(STRING_ELT(parameters, k))));
        SEXP period_stages = list_element(item, "stages");
        for (R_xlen_t s = 0; s < XLENGTH(period_stages); ++s)
            check(holder, ectophys_period_stage(call, CHAR(STRING_ELT(period_stages, s))));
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
                SET_STRING_ELT(values, (R_xlen_t)i, Rf_mkChar(ectophys_result_text(call, j, i)));
        }
        else
        {
            values = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)rows));
            ectophys_result_numbers(call, j, REAL(values));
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

/* A run: environment is a list of numeric columns, or microclimate a list prepared by
 * r/R/ectophys.R (with behaviour); life_cycle a life cycle, or NULL for one animal. */
SEXP r_ectophys_model_run(SEXP parameters, SEXP environment, SEXP microclimate, SEXP life_cycle)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    if (life_cycle != R_NilValue)
        give_life_cycle(holder, call, life_cycle);
    if (microclimate != R_NilValue)
        give_microclimate(holder, call, microclimate);
    else if (environment != R_NilValue)
        give_environment(holder, call, environment);
    check(holder, ectophys_run(call));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(2);
    return result;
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
    give_environment(holder, call, environment);
    give_parameters(holder, call, parameters, 0);
    check(holder, ectophys_core_from_skin(call));
    SEXP result = PROTECT(result_list(call));
    end_call(holder);
    UNPROTECT(2);
    return result;
}

/* The environment table of a microhabitat (surface, water, retreat_open_<d>cm or
 * retreat_shade_<d>cm) from a microclimate list; substrate_depth_index: the soil depth of the
 * substrate at the surface, an index into the microclimate's depths (0 = surface); in water the
 * animal is at water_depth_fraction of the pond.
 * Returns list(columns = <named list>, soil_node = <0-based index of the substrate's soil depth>). */
SEXP r_ectophys_microhabitat_environment(SEXP microclimate, SEXP microhabitat, SEXP shade_percent,
                                         SEXP substrate_depth_index, SEXP water_depth_fraction, SEXP water_properties)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_microclimate(holder, call, microclimate);
    uint64_t soil_depth_index = 0;
    check(holder, ectophys_microhabitat_environment(call, text_argument(holder, microhabitat), Rf_asReal(shade_percent),
                                                    (uint64_t)Rf_asInteger(substrate_depth_index),
                                                    Rf_asReal(water_depth_fraction),
                                                    text_argument(holder, water_properties), &soil_depth_index));
    SEXP columns = PROTECT(result_columns(call));
    SEXP depth_index = PROTECT(Rf_ScalarInteger((int)soil_depth_index));
    const char *const names[] = {"columns", "soil_node"};
    const SEXP values[] = {columns, depth_index};
    SEXP result = PROTECT(named_list(names, values, 2));
    end_call(holder);
    UNPROTECT(4);
    return result;
}

/* One decision of behaviour at one hour of a microclimate, for an animal with a given core
 * temperature and body mass in a given place; returns list(steps = <the steps of the rules in
 * words>, options = <columns: every option predicted, with its step>, chosen = <row of the
 * chosen option, 1-based, or NA when it was not predicted>, place = <the place chosen, in
 * words>). */
SEXP r_ectophys_explain_behaviour(SEXP parameters, SEXP microclimate, SEXP hour, SEXP temperature_core_C,
                                  SEXP body_mass_kg, SEXP microhabitat, SEXP shade_percent, SEXP water_depth_fraction,
                                  SEXP time_since_contact_s)
{
    SEXP holder;
    EctophysCall *call = begin_call(&holder);
    give_parameters(holder, call, parameters, 0);
    give_microclimate(holder, call, microclimate);
    check(holder,
          ectophys_explain_behaviour(call, Rf_asInteger(hour), Rf_asReal(temperature_core_C), Rf_asReal(body_mass_kg),
                                     text_argument(holder, microhabitat), Rf_asReal(shade_percent),
                                     Rf_asReal(water_depth_fraction), Rf_asReal(time_since_contact_s)));
    SEXP options = PROTECT(result_columns(call));
    /* the shade of a place out of the sun and the depth of a place out of the water do not
     * apply: R's NA (the library's NaN) */
    const char *const not_applicable[] = {"shade_percent", "water_depth_fraction"};
    for (int k = 0; k < 2; ++k)
    {
        SEXP column = list_element(options, not_applicable[k]);
        for (R_xlen_t i = 0; i < XLENGTH(column); ++i)
            if (ISNAN(REAL(column)[i]))
                REAL(column)[i] = NA_REAL;
    }
    const uint64_t step_count = ectophys_explanation_step_count(call);
    SEXP steps = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)step_count));
    for (uint64_t i = 0; i < step_count; ++i)
        SET_STRING_ELT(steps, (R_xlen_t)i, Rf_mkChar(ectophys_explanation_step(call, i)));
    const uint64_t chosen_row = ectophys_explanation_chosen(call);
    SEXP chosen = PROTECT(Rf_ScalarInteger(chosen_row == 0 ? NA_INTEGER : (int)chosen_row));
    SEXP place = PROTECT(Rf_mkString(ectophys_explanation_place(call)));
    const char *const names[] = {"steps", "options", "chosen", "place"};
    const SEXP values[] = {steps, options, chosen, place};
    SEXP result = PROTECT(named_list(names, values, 4));
    end_call(holder);
    UNPROTECT(6);
    return result;
}

/* every parameter with its kind (parameters, settings or environment), group, default and
 * description, as a data frame of texts */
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
