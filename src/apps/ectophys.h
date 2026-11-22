/* The model as a C library (./build.sh library: bin/libectophys.so). Functions that can fail return
 * 1 and keep the call's first error; later ones then do nothing and return 1. Inputs are copied.
 * Returned texts live until ectophys_end, results until the next calculation. One thread per call. */

#ifndef ECTOPHYS_APPS_ECTOPHYS_H
#define ECTOPHYS_APPS_ECTOPHYS_H

#include <stdint.h>

/* C names, exported from a library built with -fvisibility=hidden (a Windows DLL exports all) */
#if defined(_WIN32)
#define ECTOPHYS_VISIBLE
#else
#define ECTOPHYS_VISIBLE __attribute__((visibility("default")))
#endif
#ifdef __cplusplus
#define ECTOPHYS_API extern "C" ECTOPHYS_VISIBLE
#else
#define ECTOPHYS_API ECTOPHYS_VISIBLE
#endif

typedef struct EctophysCall EctophysCall;

/* a new call has every value at its default */
ECTOPHYS_API EctophysCall *ectophys_begin(void);
ECTOPHYS_API void ectophys_end(EctophysCall *call);
/* "" when there is none */
ECTOPHYS_API const char *ectophys_error(const EctophysCall *call);

/* ---- what a calculation is given ---- */

/* a parameter, setting or environment condition, as text ("8", "cylinder", "0.1, 0.2") */
ECTOPHYS_API int ectophys_parameter(EctophysCall *call, const char *key, const char *value);

/* A life cycle: stages start from the defaults, not ectophys_parameter. Period functions apply to the
 * last period; days and hours_of_day as text ("80-150, 200", NULL: any), hours non-zero per hour. */
ECTOPHYS_API int ectophys_life_cycle(EctophysCall *call);
ECTOPHYS_API int ectophys_stage_parameter(EctophysCall *call, const char *stage, const char *key, const char *value);
ECTOPHYS_API int ectophys_period(EctophysCall *call, const char *name, const char *days, const char *hours_of_day,
                                 const double *hours, uint64_t hour_count);
ECTOPHYS_API int ectophys_period_stage(EctophysCall *call, const char *stage);
ECTOPHYS_API int ectophys_period_parameter(EctophysCall *call, const char *key, const char *value);

/* NaN: the column's default; values NULL: an error where read. Unknown names skipped, twice fails. */
ECTOPHYS_API int ectophys_environment_column(EctophysCall *call, const char *name, const double *values,
                                             uint64_t count);

/* A field of struct Microclimate (open_/shaded_ prefixed per side): 1 x 1, hours x 1, or hours x
 * nodes column-major. An unknown name fails; consistency is checked at the calculation. */
ECTOPHYS_API int ectophys_microclimate(EctophysCall *call, const char *name, const double *values, uint64_t rows,
                                       uint64_t columns);

/* a folder from write_model_input(); its environment.txt is left to the caller */
ECTOPHYS_API int ectophys_microclimate_folder(EctophysCall *call, const char *folder);
/* a "key = value" file read into text columns key, value; a [section] fails */
ECTOPHYS_API int ectophys_value_file(EctophysCall *call, const char *path);
/* a life cycle file read into text columns section, key, value, selection (hours: a file path) */
ECTOPHYS_API int ectophys_life_cycle_rows(EctophysCall *call, const char *path);
/* an environment table (CSV) read as the command line reads it; a text column comes back missing */
ECTOPHYS_API int ectophys_table_file(EctophysCall *call, const char *path);
/* a period's hours file (CSV, 0 or 1 in its first column) read into one number column */
ECTOPHYS_API int ectophys_period_hours_file(EctophysCall *call, const char *path);
/* ---- the calculations; each one replaces the result of the one before ---- */

/* from the microclimate if one was given (behaviour chooses the place hourly), else the table */
ECTOPHYS_API int ectophys_run(EctophysCall *call);
/* the energy budget alone, from time_s, temperature_core_C and foraging in the environment table */
ECTOPHYS_API int ectophys_run_deb(EctophysCall *call);
/* ectophys_run on each call, on `threads` threads; returns how many failed */
ECTOPHYS_API uint64_t ectophys_run_calls(EctophysCall *const *calls, uint64_t count, uint64_t threads);
/* areas, lengths, volume and internal conductances for each standard mass (none: the parameters') */
ECTOPHYS_API int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count);
/* T_c from Eq. 7 at steady state with the temperature_skin_C of every row of the environment */
ECTOPHYS_API int ectophys_core_from_skin(EctophysCall *call);
/* the environment table a run without behaviour takes from the microclimate */
ECTOPHYS_API int ectophys_place_environment(EctophysCall *call);
/* writes the microclimate to an existing folder; removes files of tables not given */
ECTOPHYS_API int ectophys_write_microclimate_folder(EctophysCall *call, const char *folder);
/* a value of the moment for ectophys_explain_behaviour; day_of_year, hour, temperature_core_C required */
ECTOPHYS_API int ectophys_moment(EctophysCall *call, const char *name, const char *value);
/* one behaviour decision: a result row per option; steps and place in ectophys_explanation_* */
ECTOPHYS_API int ectophys_explain_behaviour(EctophysCall *call);
/* every parameter, setting and condition, with its default and allowed values, as text columns */
ECTOPHYS_API int ectophys_parameter_table(EctophysCall *call);
/* fails unless every name is known, of the group and given once; caller is named in the message */
ECTOPHYS_API int ectophys_check_values(EctophysCall *call, const char *group, const char *const *names, uint64_t count,
                                       const char *caller);

/* ---- the result ---- */

ECTOPHYS_API uint64_t ectophys_result_rows(const EctophysCall *call);
ECTOPHYS_API uint64_t ectophys_result_columns(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_name(const EctophysCall *call, uint64_t column);
/* 1 for a text column, 0 for numbers */
ECTOPHYS_API int ectophys_result_is_text(const EctophysCall *call, uint64_t column);
/* values: room for ectophys_result_rows; NaN = missing */
ECTOPHYS_API void ectophys_result_numbers(const EctophysCall *call, uint64_t column, double *values);
/* dates are texts ("2015-07-01 13:00"); NULL for a missing cell, "" for a column that is not text */
ECTOPHYS_API const char *ectophys_result_text(const EctophysCall *call, uint64_t column, uint64_t row);
/* what a run reports besides its rows (how it ended, solver steps) */
ECTOPHYS_API uint64_t ectophys_result_info_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_info_name(const EctophysCall *call, uint64_t index);
ECTOPHYS_API const char *ectophys_result_info_value(const EctophysCall *call, uint64_t index);

/* of ectophys_explain_behaviour, in words */
ECTOPHYS_API uint64_t ectophys_explanation_step_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_explanation_step(const EctophysCall *call, uint64_t index);
ECTOPHYS_API const char *ectophys_explanation_place(const EctophysCall *call);

#endif
