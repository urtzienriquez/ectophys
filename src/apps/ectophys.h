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
 * inputs are given by name, as in R and in the parameter files (the names and groups of every
 * parameter: ectophys_parameter_table), so that a new parameter or column changes no function here.
 * Text and numbers given are copied: the caller's may go once a function returns. Texts given
 * back stay until ectophys_end, results until the next calculation of the call. A call is used
 * by one thread at a time; calls on different threads are independent. */

#ifndef ECTOPHYS_APPS_ECTOPHYS_H
#define ECTOPHYS_APPS_ECTOPHYS_H

#include <stdint.h>

/* every function of the interface: with C's names (no C++ name mangling), and shown by the
 * shared library (built with -fvisibility=hidden; a Windows DLL shows every function) */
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
 * given last. It holds where every selection given holds: its days of the year and its hours
 * of the day, as text ("80-150, 200"; none: NULL or ""), and per hour of the environment not 0
 * (hours; none: NULL and 0). */
ECTOPHYS_API int ectophys_life_cycle(EctophysCall *call);
ECTOPHYS_API int ectophys_stage_parameter(EctophysCall *call, const char *stage, const char *key, const char *value);
ECTOPHYS_API int ectophys_period(EctophysCall *call, const char *name, const char *days, const char *hours_of_day,
                                 const double *hours, uint64_t hour_count);
ECTOPHYS_API int ectophys_period_stage(EctophysCall *call, const char *stage);
ECTOPHYS_API int ectophys_period_parameter(EctophysCall *call, const char *key, const char *value);

/* A column of the environment table, one value per row (NaN: the default of the column); values
 * NULL: a column of text, an error where the model reads it. Unknown names are skipped; a name
 * given twice is an error. */
ECTOPHYS_API int ectophys_environment_column(EctophysCall *call, const char *name, const double *values,
                                             uint64_t count);

/* A value of the microclimate (the fields of struct Microclimate, src/environment/microhabitats.h,
 * open_ and shaded_ before those of each side: open_temperature_air_C, shaded_soil_temperature_C,
 * ...): a number (1 x 1), one value per hour (hours x 1), or a soil or water table, one row per
 * hour and one column per node, stored column after column (as R and Julia store a matrix).
 * An unknown name fails; the values are checked against each other when a calculation uses
 * them. */
ECTOPHYS_API int ectophys_microclimate(EctophysCall *call, const char *name, const double *values, uint64_t rows,
                                       uint64_t columns);

/* A microclimate folder written by write_model_input() in R or Julia
 * (src/environment/microclimate_input.h): its values, as ectophys_microclimate gives them. Its
 * environment.txt is the caller's to read (as conditions). */
ECTOPHYS_API int ectophys_microclimate_folder(EctophysCall *call, const char *folder);
/* A file of "key = value" lines (a parameter, settings or conditions file; "#" starts a comment),
 * its keys checked as the command line does, as columns of texts: key and value (a number written
 * to be read back exactly, a flag true or false). A section fails: it belongs in a life cycle file. */
ECTOPHYS_API int ectophys_value_file(EctophysCall *call, const char *path);
/* A life cycle file (the animal's lines, then [stage ...] and [period ...] sections), read as the
 * command line reads it, as columns of texts: section ("" before the first, else "stage <stage>" or
 * "period <name>", each once; its header a row with an empty key), key, value (as
 * ectophys_value_file gives it; of a period's hours, the path of its file, beside the life cycle
 * file unless absolute), and selection ("true" for a key of a period that says when it holds:
 * stages, days, hours_of_day, hours). */
ECTOPHYS_API int ectophys_life_cycle_rows(EctophysCall *call, const char *path);
/* A period's hours file of a life cycle file (a CSV file, a 0 or 1 per hour in its first column),
 * read as the command line reads it: one column of numbers, hours. */
ECTOPHYS_API int ectophys_period_hours_file(EctophysCall *call, const char *path);
/* ---- the calculations; each one replaces the result of the one before ---- */

/* a run, from the microclimate if one was given (behaviour chooses the place every hour),
 * otherwise from the environment table */
ECTOPHYS_API int ectophys_run(EctophysCall *call);
/* The energy budget alone, from the environment table (time_s, temperature_core_C, foraging; and
 * day_of_year for a breeding season on a day): in mode given, with the DEB model of the settings
 * (the standard one when deb = none). R's and Julia's run_deb. */
ECTOPHYS_API int ectophys_run_deb(EctophysCall *call);
/* Many runs at once: ectophys_run on each call, on `threads` threads (each call has its own
 * memory and error: read each one's result, or error, after). Returns how many failed. */
ECTOPHYS_API uint64_t ectophys_run_calls(EctophysCall *const *calls, uint64_t count, uint64_t threads);
/* the body geometry (areas, lengths, volume, internal conductances) for each standard mass (none:
 * the standard_mass_g of the parameters) */
ECTOPHYS_API int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count);
/* T_c from Eq. 7 at steady state with the temperature_skin_C of every row of the environment */
ECTOPHYS_API int ectophys_core_from_skin(EctophysCall *call);
/* The environment table of the animal's usual place (the parameters microhabitat,
 * shade_percent and water_depth_fraction; its ground at substrate_soil_node) from the
 * microclimate: what a run without behaviour takes from it. */
ECTOPHYS_API int ectophys_place_environment(EctophysCall *call);
/* The microclimate given, checked as a run reads it, written to a folder that exists, as the
 * command line, R and Julia read it: its files (a table not given: its file removed) and
 * environment.txt (the environment conditions that differ from their defaults, the latitude, ...,
 * every digit). */
ECTOPHYS_API int ectophys_write_microclimate_folder(EctophysCall *call, const char *folder);
/* A value of the moment of ectophys_explain_behaviour, by its name, as text: day_of_year, hour
 * and temperature_core_C (needed); hydration (m / W), microhabitat, shade_percent,
 * water_depth_fraction and time_since_contact_s (by default 1, surface, 0, 0, 3600 s on its soil),
 * orientation and body_state (by default the parameters'), recovering (0, or 1 while drinking back
 * to hydration_resume) and thirsty (0, or 1 when thirsty in the hour before). */
ECTOPHYS_API int ectophys_moment(EctophysCall *call, const char *name, const char *value);
/* One decision of behaviour, at the hour of the microclimate of the moment's day of the year and
 * hour of the day, for the animal of the parameters in the state of the moment. The result: every
 * option predicted, a row each (chosen: 1 for the one chosen); the steps of the rules in words and
 * the place chosen (ectophys_explanation_*). */
ECTOPHYS_API int ectophys_explain_behaviour(EctophysCall *call);
/* every parameter (animal parameter, run setting and environment condition): name, group, type,
 * topic, hourly ("true" for a condition that may be given hourly), default, allowed (a number's range, a
 * keyword's words), description (all text) */
ECTOPHYS_API int ectophys_parameter_table(EctophysCall *call);
/* Names given to the constructor of a group ("animal_parameters", "run_settings" or
 * "environment_conditions"): each known, of that group and given once, as every front end checks
 * them; caller names the constructor in the message (an unknown name with the closest known ones). */
ECTOPHYS_API int ectophys_check_values(EctophysCall *call, const char *group, const char *const *names, uint64_t count,
                                       const char *caller);

/* ---- the result ---- */

ECTOPHYS_API uint64_t ectophys_result_rows(const EctophysCall *call);
ECTOPHYS_API uint64_t ectophys_result_columns(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_name(const EctophysCall *call, uint64_t column);
/* 1 for a column of texts, 0 for one of numbers */
ECTOPHYS_API int ectophys_result_is_text(const EctophysCall *call, uint64_t column);
/* copies the numbers of a column into values (room for ectophys_result_rows; NaN = missing) */
ECTOPHYS_API void ectophys_result_numbers(const EctophysCall *call, uint64_t column, double *values);
/* a text of a column of texts (a date is a text, "2015-07-01 13:00"); NULL when missing */
ECTOPHYS_API const char *ectophys_result_text(const EctophysCall *call, uint64_t column, uint64_t row);
/* what a run reports besides its rows (how it ended, the solver's steps), as names and texts */
ECTOPHYS_API uint64_t ectophys_result_info_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_result_info_name(const EctophysCall *call, uint64_t index);
ECTOPHYS_API const char *ectophys_result_info_value(const EctophysCall *call, uint64_t index);

/* of ectophys_explain_behaviour: the steps in words, and the place chosen, in words */
ECTOPHYS_API uint64_t ectophys_explanation_step_count(const EctophysCall *call);
ECTOPHYS_API const char *ectophys_explanation_step(const EctophysCall *call, uint64_t index);
ECTOPHYS_API const char *ectophys_explanation_place(const EctophysCall *call);

#endif
