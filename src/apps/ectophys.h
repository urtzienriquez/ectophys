/* The model as a C library, for any language that can call C: R (src/apps/r_glue.c), Julia
 * (ccall), Python (ctypes), C and C++. Built by ./build.sh library into bin/libectophys.so.
 *
 * A call holds what a calculation needs and what it gives back, in its own memory:
 *
 *   EctophysCall *call = ectophys_begin();
 *   ectophys_parameter(call, "standard_mass_g", "8");              // the animal
 *   ectophys_environment_column(call, "time_s", times, hours);     // the environment, or
 *   ectophys_microclimate(call, "solar_global_W_m2", solar, hours, 1); // a microclimate
 *   ...
 *   if (ectophys_run(call) != 0)
 *       printf("%s\n", ectophys_error(call));
 *   for (uint64_t j = 0; j < ectophys_result_columns(call); ++j)
 *       ectophys_result_numbers(call, j, values);  // values: room for ectophys_result_rows()
 *   ectophys_end(call);                            // frees everything of the call
 *
 * Every function that can fail returns 0, or 1 on an error; the first error of a call is kept
 * (ectophys_error), and every later function of the call returns 1 without doing anything. The
 * inputs are given by name, as in R and in the parameter files (the names and kinds of every
 * value: ectophys_parameter_table), so that a new parameter or column changes no function here.
 * Text and numbers given are copied: the caller's may go once a function returns. Texts given
 * back stay until ectophys_end, results until the next calculation of the call. A call is used
 * by one thread at a time; calls on different threads are independent. */

#ifndef ECTOPHYS_APPS_ECTOPHYS_H
#define ECTOPHYS_APPS_ECTOPHYS_H

#include <stdint.h>

/* every function of the interface: with C's names (no C++ name mangling), and shown by the
 * shared library (built with -fvisibility=hidden) */
#ifdef __cplusplus
#define ECTOPHYS_API extern "C" __attribute__((visibility("default")))
#else
#define ECTOPHYS_API __attribute__((visibility("default")))
#endif

typedef struct EctophysCall EctophysCall;

/* a new call (every value at its default), and its end */
ECTOPHYS_API EctophysCall *ectophys_begin(void);
ECTOPHYS_API void ectophys_end(EctophysCall *call);
/* the error of the call, "" when there is none */
ECTOPHYS_API const char *ectophys_error(const EctophysCall *call);

/* ---- what a calculation is given ---- */

/* a parameter, setting or environment condition of the animal, as text ("8", "cylinder",
 * "0.1, 0.2") */
ECTOPHYS_API int ectophys_parameter(EctophysCall *call, const char *key, const char *value);

/* A life cycle: its parameters per stage ("embryo", "larva", "juvenile", "adult") and per
 * period. ectophys_life_cycle, or the first of the others, makes the run a life cycle, every
 * stage starting from the defaults (not from ectophys_parameter). A period is given by
 * ectophys_period, then its stages (none: all) and its parameters, which apply to the period
 * given last. hours: per hour of the microclimate, not 0 in the period. */
ECTOPHYS_API int ectophys_life_cycle(EctophysCall *call);
ECTOPHYS_API int ectophys_stage_parameter(EctophysCall *call, const char *stage, const char *key, const char *value);
ECTOPHYS_API int ectophys_period(EctophysCall *call, const char *name, const double *hours, uint64_t hour_count);
ECTOPHYS_API int ectophys_period_stage(EctophysCall *call, const char *stage);
ECTOPHYS_API int ectophys_period_parameter(EctophysCall *call, const char *key, const char *value);

/* A column of the environment table, one value per row (NaN: the default of the column).
 * Unknown names are skipped; a name given twice is an error. */
ECTOPHYS_API int ectophys_environment_column(EctophysCall *call, const char *name, const double *values,
                                             uint64_t count);

/* A value of the microclimate (the fields of struct Microclimate, src/environment/microhabitats.h,
 * open_ and shaded_ before those of each side: open_temperature_air_C, shaded_soil_temperature_C,
 * ...): a number (1 x 1), one value per hour (hours x 1), or a soil or water table, one row per
 * hour and one column per node, stored column after column (as R and Julia store a matrix).
 * Unknown names are skipped; the values are checked against each other when a calculation
 * uses them. */
ECTOPHYS_API int ectophys_microclimate(EctophysCall *call, const char *name, const double *values, uint64_t rows,
                                       uint64_t columns);

/* ---- the calculations; each one replaces the result of the one before ---- */

/* a run, from the microclimate if one was given (behaviour chooses the place every hour),
 * otherwise from the environment table */
ECTOPHYS_API int ectophys_run(EctophysCall *call);
/* the body geometry (areas, lengths, volume, internal conductances) for each standard mass */
ECTOPHYS_API int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count);
/* T_c from Eq. 7 at steady state with the temperature_skin_C of every row of the environment */
ECTOPHYS_API int ectophys_core_from_skin(EctophysCall *call);
/* The environment table of a microhabitat ("surface", "water", "retreat_open_<d>cm",
 * "retreat_shade_<d>cm") of the microclimate; substrate_depth_index: the soil depth of the
 * substrate at the surface, an index into the microclimate's depths (0 = surface).
 * soil_depth_index: the soil depth of the place's substrate (0-based). */
ECTOPHYS_API int ectophys_microhabitat_environment(EctophysCall *call, const char *microhabitat, double shade_percent,
                                                   uint64_t substrate_depth_index, double water_depth_fraction,
                                                   const char *water_properties, uint64_t *soil_depth_index);
/* One decision of behaviour at an hour (0-based) of the microclimate, for the animal of the
 * parameters with a core temperature and body mass, in a place. The result: every option
 * predicted, a row each; the steps of the rules in words (ectophys_explanation_*). */
ECTOPHYS_API int ectophys_explain_behaviour(EctophysCall *call, int64_t hour, double temperature_core_C,
                                            double body_mass_kg, const char *microhabitat, double shade_percent,
                                            double water_depth_fraction, double time_since_contact_s);
/* every parameter, setting and environment condition: name, kind, type, group, default,
 * description (all text) */
ECTOPHYS_API int ectophys_parameter_table(EctophysCall *call);

/* ---- the result ---- */

ECTOPHYS_API uint64_t ectophys_result_rows(const EctophysCall *call);
ECTOPHYS_API uint64_t ectophys_result_columns(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_name(const EctophysCall *call, uint64_t column);
/* 1 for a column of texts, 0 for one of numbers */
ECTOPHYS_API int ectophys_result_is_text(const EctophysCall *call, uint64_t column);
/* copies the numbers of a column into values (room for ectophys_result_rows; NaN = missing) */
ECTOPHYS_API void ectophys_result_numbers(const EctophysCall *call, uint64_t column, double *values);
ECTOPHYS_API const char *ectophys_result_text(const EctophysCall *call, uint64_t column, uint64_t row);
/* what a run reports besides its rows (how it ended, the solver's steps), as names and texts */
ECTOPHYS_API uint64_t ectophys_result_info_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_info_name(const EctophysCall *call, uint64_t index);
ECTOPHYS_API const char *ectophys_result_info_value(const EctophysCall *call, uint64_t index);

/* of ectophys_explain_behaviour: the steps in words, the row of the option chosen (1-based; 0
 * when it was not predicted) and the place chosen, in words */
ECTOPHYS_API uint64_t ectophys_explanation_step_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_explanation_step(const EctophysCall *call, uint64_t index);
ECTOPHYS_API uint64_t ectophys_explanation_chosen(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_explanation_place(const EctophysCall *call);

#endif
